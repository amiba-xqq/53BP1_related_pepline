#!/usr/bin/env python3
"""Standard-library QC: real paired FASTQ lengths and fastp JSON summaries."""
import argparse
import collections
import csv
import gzip
import json
from pathlib import Path

ADAPTER1 = 'AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC'
ADAPTER2 = 'GATCGTCGGACTGTAGAACTCTGAACGTGTAGATCTCGGTGGTCGCCGTATCATT'


def read_record(handle):
    name = handle.readline()
    if not name:
        return None
    seq, plus, quality = handle.readline(), handle.readline(), handle.readline()
    if not quality or not name.startswith('@') or not plus.startswith('+'):
        raise ValueError('Truncated or malformed four-line FASTQ record')
    seq, quality = seq.rstrip('\r\n'), quality.rstrip('\r\n')
    if len(seq) != len(quality):
        raise ValueError('Sequence and quality lengths differ: ' + name.strip())
    name = name.split()[0][1:]
    # Compare the shared identifier even when the mates have /1 and /2 suffixes.
    if name.endswith(('/1', '/2')):
        name = name[:-2]
    return name, seq.upper()


def inspect_pairs(r1, r2, limit):
    # Keep a separate length histogram for each mate over the first limit pairs.
    hist = [collections.Counter(), collections.Counter()]
    residual = [0, 0]
    same_length = 0
    complementary = 0
    count = 0
    complement = str.maketrans('ACGTN', 'TGCAN')
    with gzip.open(r1, 'rt', encoding='ascii') as one, gzip.open(r2, 'rt', encoding='ascii') as two:
        for _ in range(limit):
            a, b = read_record(one), read_record(two)
            if a is None and b is None:
                break
            if a is None or b is None:
                raise ValueError('R1 and R2 have different record counts within checked range')
            if a[0] != b[0]:
                raise ValueError('Pair names differ: {} vs {}'.format(a[0], b[0]))
            count += 1
            for i, (record, adapter) in enumerate(((a, ADAPTER1), (b, ADAPTER2))):
                hist[i][len(record[1])] += 1
                # Count reads containing the adapter prefix once, regardless of the number of matches.
                residual[i] += adapter[:12] in record[1]
            same_length += len(a[1]) == len(b[1])
            complementary += a[1] == b[1].translate(complement)[::-1]
    result = {
        'pairs_checked': count,
        'sampling': 'first N output pairs; not a random sample or a full-file validation',
        'same_length_pairs': same_length,
        'exact_reverse_complement_pairs': complementary,
        'residual_screen': 'exact presence of the expected adapter first 12 nt; screening only',
    }
    for i, adapter in enumerate((ADAPTER1, ADAPTER2)):
        h = hist[i]
        result['R' + str(i + 1)] = {
            'mean_length_sampled': round(sum(k * v for k, v in h.items()) / count, 3) if count else None,
            'mode_length_sampled': h.most_common(1)[0][0] if count else None,
            'length_18_30_pct_sampled': round(100 * sum(v for k, v in h.items() if 18 <= k <= 30) / count, 3) if count else None,
            'length_gt60_pct_sampled': round(100 * sum(v for k, v in h.items() if k > 60) / count, 3) if count else None,
            'adapter_12mer': adapter[:12],
            'adapter_12mer_reads': residual[i],
            'adapter_12mer_pct_sampled': round(100 * residual[i] / count, 4) if count else None,
        }
    return result, hist


def summarize(paths):
    rows = []
    for path in paths:
        with path.open(encoding='utf-8-sig') as handle:
            j = json.load(handle)
        before, after = j['summary']['before_filtering'], j['summary']['after_filtering']
        ins, adapter = j.get('insert_size', {}), j.get('adapter_cutting', {})
        known = sum(ins.get('histogram', []))
        unknown = ins.get('unknown', 0)
        # fastp counts individual reads. Divide by two for the paired-only summary used at alignment.
        raw = before['total_reads']
        clean = after['total_reads']
        rows.append({
            'sample': path.stem,
            'fastp_version': j['summary'].get('fastp_version', ''),
            'raw_pairs': raw // 2,
            'clean_pairs': clean // 2,
            'retained_pairs_pct': round(100 * clean / raw, 3) if raw else 0,
            'R1_mean_length': after.get('read1_mean_length', ''),
            'R2_mean_length': after.get('read2_mean_length', ''),
            'insert_size_peak_overlap_estimate': ins.get('peak', ''),
            'insert_size_assessed_pairs': known + unknown,
            'insert_size_unknown_pct_of_assessed': round(100 * unknown / (known + unknown), 3) if known + unknown else '',
            'adapter_trimmed_reads_pct_of_raw_mates': round(100 * adapter.get('adapter_trimmed_reads', 0) / raw, 3) if raw else 0,
            'Q30_pct_after': round(100 * after.get('q30_rate', 0), 3),
            'duplication_pct_reported': round(100 * j.get('duplication', {}).get('rate', 0), 3),
            'R1_adapter': adapter.get('read1_adapter_sequence', ''),
            'R2_adapter': adapter.get('read2_adapter_sequence', ''),
        })
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='action', required=True)
    p = sub.add_parser('pairs')
    p.add_argument('r1', type=Path)
    p.add_argument('r2', type=Path)
    p.add_argument('--limit', type=int, default=100000)
    p.add_argument('--out-prefix', type=Path)
    s = sub.add_parser('summarize')
    s.add_argument('directory', type=Path)
    s.add_argument('--out', type=Path, required=True)
    s.add_argument('--samples', nargs='+')
    args = parser.parse_args()
    if args.action == 'pairs':
        if args.limit < 1:
            parser.error('--limit must be positive')
        result, hist = inspect_pairs(args.r1, args.r2, args.limit)
        if args.out_prefix:
            prefix = str(args.out_prefix)
            with open(prefix + '.json', 'x', encoding='utf-8') as handle:
                json.dump(result, handle, indent=2)
                handle.write('\n')
            with open(prefix + '.lengths.tsv', 'x', encoding='utf-8', newline='') as handle:
                writer = csv.writer(handle, delimiter='\t', lineterminator='\n')
                writer.writerow(['length_nt', 'R1_sampled_reads', 'R2_sampled_reads'])
                for length in sorted(set(hist[0]) | set(hist[1])):
                    writer.writerow([length, hist[0][length], hist[1][length]])
        print(json.dumps(result, ensure_ascii=False))
    else:
        paths = [args.directory / (sample + '.json') for sample in args.samples] if args.samples else sorted(args.directory.glob('*.json'))
        if not paths:
            parser.error('No JSON reports found')
        rows = summarize(paths)
        with args.out.open('w', encoding='utf-8', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
        print('Wrote {} sample summaries to {}'.format(len(rows), args.out))


if __name__ == '__main__':
    main()
