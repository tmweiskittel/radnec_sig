#!/usr/bin/env python3
"""Read-only inventory of local and GCS results. Standard library only."""
import argparse
import base64
import csv
import datetime as dt
import hashlib
import json
from pathlib import Path
import subprocess
from collections import defaultdict


def write_tsv(path, rows, fields):
    with path.open('w', newline='', encoding='utf-8') as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def md5_file(path):
    digest = hashlib.md5()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            digest.update(block)
    return base64.b64encode(digest.digest()).decode('ascii')


def normalize_object(record, prefix):
    # Preserve the raw response as the authoritative inventory if a CLI version
    # supplies fields not recognized here. Never infer identity from basenames.
    resource = record.get('resource', {})
    if not isinstance(resource, dict):
        resource = {}
    metadata = record.get('metadata', {})
    if not isinstance(metadata, dict):
        metadata = {}
    meta = {**resource, **metadata, **record}
    url = meta.get('url') or meta.get('storage_url') or ''
    if isinstance(url, dict):
        url = url.get('url', '')
    name = meta.get('name', '')
    if not url and isinstance(name, str) and name.startswith('gs://'):
        url = name
    if not url and isinstance(name, str) and name:
        bucket = meta.get('bucket') or prefix[5:].split('/')[0]
        url = 'gs://' + str(bucket) + '/' + name.lstrip('/')
    if not isinstance(url, str) or not url.startswith(prefix):
        return None
    # Prefer the object name, which does not contain the URL generation suffix.
    if isinstance(name, str) and name and not name.startswith('gs://'):
        bucket = meta.get('bucket') or prefix[5:].split('/')[0]
        url = 'gs://' + str(bucket) + '/' + name.lstrip('/')
    else:
        head, sep, tail = url.rpartition('#')
        if sep and tail.isdigit():
            url = head
    if not url.startswith(prefix):
        return None
    size = meta.get('size', meta.get('content_length'))
    if size is None:
        return None  # Prefix records are not file objects.
    return {
        'relative_path': url[len(prefix):], 'url': url, 'size_bytes': int(size),
        'updated_utc': meta.get('updated', meta.get('update_time', meta.get('creation_time', ''))),
        'md5_base64': meta.get('md5Hash', meta.get('md5_hash', '')) or '',
        'crc32c': meta.get('crc32c', meta.get('crc32c_hash', '')) or '',
        'generation': str(meta.get('generation', '')),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--local', default='results')
    parser.add_argument('--bucket', default='gs://weiskittel-projects1/radnecrosis/klughammer_data/results/')
    parser.add_argument('--output', default='audit/storage_inventory')
    parser.add_argument('--resume', help='Existing inventory folder; reuse saved VM checksums and bucket JSON')
    args = parser.parse_args()
    local = Path(args.local).resolve()
    if not local.is_dir():
        parser.error('Local results directory does not exist: ' + str(local))
    prefix = args.bucket.rstrip('/') + '/'
    if not prefix.startswith('gs://'):
        parser.error('--bucket must be a gs:// prefix')
    out_root = Path(args.output).resolve()
    if out_root == local or local in out_root.parents:
        parser.error('Inventory output must be outside the results directory')
    if args.resume:
        out = Path(args.resume).resolve()
        if not out.is_dir():
            parser.error('Resume directory does not exist: ' + str(out))
        if out == local or local in out.parents:
            parser.error('Resume directory must be outside results')
        with (out / 'vm_files.tsv').open(newline='', encoding='utf-8') as handle:
            local_rows = list(csv.DictReader(handle, delimiter='\t'))
        for row in local_rows:
            row['size_bytes'] = int(row['size_bytes'])
        records = json.loads((out / 'bucket_listing_raw.json').read_text(encoding='utf-8'))
        errors = []
        print('Reusing saved VM inventory and bucket listing:', out, flush=True)
    else:
        stamp = dt.datetime.now(dt.timezone.utc).strftime('%Y%m%dT%H%M%S_%fZ')
        out = out_root / stamp
        out.mkdir(parents=True, exist_ok=False)
        errors = []
        local_rows = []
        for path in sorted(local.rglob('*')):
            if path.is_symlink():
                errors.append({'path': str(path), 'issue': 'Symlink skipped; target not inventoried'})
                continue
            if not path.is_file():
                continue
            try:
                before = path.stat()
                checksum = md5_file(path)
                after = path.stat()
                if before.st_size != after.st_size or before.st_mtime_ns != after.st_mtime_ns:
                    raise RuntimeError('File changed during hashing; rerun after analyses finish')
                local_rows.append({
                    'relative_path': path.relative_to(local).as_posix(), 'local_path': str(path),
                    'size_bytes': after.st_size,
                    'updated_utc': dt.datetime.fromtimestamp(after.st_mtime, dt.timezone.utc).isoformat(),
                    'md5_base64': checksum,
                })
            except (OSError, RuntimeError) as exc:
                errors.append({'path': str(path), 'issue': str(exc)})
        write_tsv(out / 'vm_files.tsv', local_rows,
                  ['relative_path', 'local_path', 'size_bytes', 'updated_utc', 'md5_base64'])
        command = ['gcloud', 'storage', 'ls', '--json', prefix + '**']
        print('Listing current bucket objects (no downloads or changes):', prefix, flush=True)
        try:
            run = subprocess.run(command, capture_output=True, text=True, check=False)
        except FileNotFoundError as exc:
            raise SystemExit('gcloud not found. Local inventory saved in ' + str(out)) from exc
        (out / 'bucket_listing_stderr.txt').write_text(run.stderr, encoding='utf-8')
        (out / 'bucket_listing_raw.json').write_text(run.stdout, encoding='utf-8')
        if run.returncode:
            raise SystemExit('Bucket listing failed; local inventory retained. See ' + str(out))
        records = json.loads(run.stdout)
    if not isinstance(records, list):
        raise SystemExit('Unexpected bucket JSON structure; inspect bucket_listing_raw.json')
    cloud = []
    for record in records:
        if not isinstance(record, dict):
            errors.append({'path': 'bucket listing', 'issue': 'Unexpected non-object record'})
            continue
        row = normalize_object(record, prefix)
        if row is not None:
            cloud.append(row)
        else:
            errors.append({'path': str(record.get('url', record.get('name', 'unknown'))),
                           'issue': 'Unparsed record or prefix; inspect raw JSON before cleanup'})
    if records and not cloud:
        raise SystemExit('No bucket objects parsed; inspect raw JSON. No comparison performed.')
    write_tsv(out / 'bucket_files.tsv', cloud,
              ['relative_path', 'url', 'size_bytes', 'updated_utc', 'md5_base64', 'crc32c', 'generation'])
    lm = {r['relative_path']: r for r in local_rows}
    cm = {r['relative_path']: r for r in cloud}
    if len(cm) != len(cloud):
        raise SystemExit('Duplicate bucket paths found; inspect raw JSON before comparison')
    comparison = []
    for path in sorted(set(lm) | set(cm)):
        a, b = lm.get(path), cm.get(path)
        if a is None:
            status = 'bucket_only'
        elif b is None:
            status = 'vm_only'
        elif a['size_bytes'] != b['size_bytes']:
            status = 'different_size'
        elif not b['md5_base64']:
            status = 'same_size_checksum_unavailable'
        elif a['md5_base64'] == b['md5_base64']:
            status = 'same_size_and_md5'
        else:
            status = 'same_size_different_md5'
        comparison.append({'relative_path': path, 'status': status,
                           'vm_size': a['size_bytes'] if a else '',
                           'bucket_size': b['size_bytes'] if b else ''})
    write_tsv(out / 'vm_bucket_comparison.tsv', comparison,
              ['relative_path', 'status', 'vm_size', 'bucket_size'])
    # Duplicate candidates within a storage location, not the expected VM/cloud backup pairs.
    duplicates = []
    group_number = 0
    for location, rows, key in [('VM', local_rows, 'local_path'), ('bucket', cloud, 'url')]:
        groups = defaultdict(list)
        for row in rows:
            if row['md5_base64']:
                groups[(row['size_bytes'], row['md5_base64'])].append(row)
        for (size, checksum), members in groups.items():
            if len(members) < 2:
                continue
            group_number += 1
            for member in members:
                duplicates.append({'group_id': group_number, 'location': location,
                                   'size_bytes': size, 'md5_base64': checksum, 'path': member[key]})
    write_tsv(out / 'duplicate_candidates.tsv', duplicates,
              ['group_id', 'location', 'size_bytes', 'md5_base64', 'path'])
    # Inventory is evidence for review, not a cleanup recommendation.
    review = [{'location': location, 'path': row[key], 'decision': 'review',
               'reason': '', 'action': 'none'}
              for location, rows, key in [('VM', local_rows, 'local_path'), ('bucket', cloud, 'url')]
              for row in rows]
    write_tsv(out / 'cleanup_review.tsv', review, ['location', 'path', 'decision', 'reason', 'action'])
    write_tsv(out / 'inventory_warnings.tsv', errors, ['path', 'issue'])
    counts = defaultdict(int)
    for row in comparison:
        counts[row['status']] += 1
    summary = {
        'local_root': str(local), 'bucket_prefix': prefix,
        'vm_files': len(local_rows), 'bucket_objects': len(cloud),
        'vm_bytes': sum(r['size_bytes'] for r in local_rows),
        'bucket_bytes': sum(r['size_bytes'] for r in cloud),
        'comparison_counts': dict(counts), 'duplicate_candidate_groups': group_number,
        'warnings': len(errors),
        'scope': 'Current objects under the specified results prefix only; no historical versions or soft-deleted objects.',
        'safety': 'No moves, uploads, deletions, or analysis changes. MD5 matches identify review candidates, not authority or obsolescence.',
    }
    (out / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n', encoding='utf-8')
    print(json.dumps(summary, indent=2))
    print('Saved inventory:', out)


if __name__ == '__main__':
    main()
