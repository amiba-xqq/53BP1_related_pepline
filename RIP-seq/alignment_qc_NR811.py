#!/usr/bin/env python3
"""Validate inputs/reference and summarize primary alignment records, not multi-hit BAM rows."""
import csv
import gzip
import hashlib
import json
from pathlib import Path
import re
import sys


def load_samples(path):
    with open(path, encoding='utf-8-sig', newline='') as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    result = {}
    for row in rows:
        sample = row['sample']
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_.-]*', sample) or sample in result:
            raise ValueError('Unsafe or duplicated sample ID: ' + sample)
        if int(row['clean_pairs']) < 1 or int(row['raw_pairs']) < int(row['clean_pairs']):
            raise ValueError('Invalid FASTQ counts: ' + sample)
        result[sample] = row
    if not result:
        raise ValueError('Empty samples table')
    return result


def validate_reference(sequences):
    # Check three contig lengths to catch common assembly or naming mismatches.
    checks = {'1': 248956422, '2': 242193529, 'M': 16569}
    checked = {}
    for chromosome, length in checks.items():
        alternatives = ['chr' + chromosome, chromosome]
        if chromosome == 'M':
            alternatives.append('MT')
        found = [name for name in alternatives if name in sequences]
        if len(found) != 1 or sequences[found[0]] != length:
            raise ValueError('Expected hg38/GRCh38 chromosome {} length {}; observed {}'.format(
                chromosome, length, {key: sequences[key] for key in found}))
        checked[found[0]] = length
    return dict(hg38_sanity_check=checked, number_of_contigs=len(sequences),
                alt_named_contigs=sum('_alt' in key for key in sequences),
                note='Chromosome lengths detect common assembly mistakes; not a full sequence identity check.')


def reference_from_fasta(path):
    sequences = {}
    name, length = None, 0
    # Hash the original FASTA bytes while counting sequence bases without line endings.
    digest = hashlib.sha256()
    with open(path, 'rb') as handle:
        for line in handle:
            digest.update(line)
            if line.startswith(b'>'):
                if name is not None:
                    sequences[name] = length
                name = line[1:].split()[0].decode('ascii')
                if name in sequences:
                    raise ValueError('Duplicated FASTA sequence name: ' + name)
                length = 0
            else:
                if name is None and line.strip():
                    raise ValueError('FASTA header missing')
                length += len(line.strip())
        if name is not None:
            sequences[name] = length
    result = validate_reference(sequences)
    result.update(fasta=str(Path(path).resolve()), sha256=digest.hexdigest())
    return result


def reference_from_index(path):
    sequences = {}
    for line in Path(path).read_text().splitlines():
        fields = line.split()
        if len(fields) >= 3 and fields[0].startswith('Sequence-'):
            sequences[fields[1]] = int(fields[-1])
    return validate_reference(sequences)


def read_fastq(handle):
    name = handle.readline()
    if not name:
        return None
    seq, plus, qual = handle.readline(), handle.readline(), handle.readline()
    seq, qual = seq.rstrip('\r\n'), qual.rstrip('\r\n')
    if not qual or not name.startswith('@') or not plus.startswith('+') or len(seq) != len(qual):
        raise ValueError('Malformed FASTQ record: ' + name.strip())
    name = name.split()[0][1:]
    if name.endswith(('/1', '/2')):
        name = name[:-2]
    return name, len(seq)


def check_fastq(r1, r2):
    count, bases1, bases2 = 0, 0, 0
    with gzip.open(r1, 'rt', encoding='ascii') as one, gzip.open(r2, 'rt', encoding='ascii') as two:
        for _ in range(1000):
            a, b = read_fastq(one), read_fastq(two)
            if a is None and b is None:
                break
            if a is None or b is None or a[0] != b[0]:
                raise ValueError('Mate names/counts differ within the first 1000 pairs')
            if min(a[1], b[1]) < 18:
                raise ValueError('Read shorter than expected fastp minimum of 18 nt')
            count += 1
            bases1 += a[1]
            bases2 += b[1]
    if not count:
        raise ValueError('Empty FASTQ')
    return dict(first_pairs_checked=count, R1_mean_sampled=bases1/count, R2_mean_sampled=bases2/count,
                note='First 1000 pairs only; full counts are checked against primary BAM records after alignment.')


def sample_summary(row, sample, limit, flags, log):
    # Combine both flagstat categories to account for all input reads.
    categories = [flags[key] for key in ('QC-passed reads', 'QC-failed reads')]
    def total(key):
        return sum(int(c[key]) for c in categories)
    # Each processed pair should contribute two primary records, even with multiple hits.
    expected = min(int(row['clean_pairs']), limit) if limit else int(row['clean_pairs'])
    if total('primary') != 2*expected or total('read1') != expected or total('read2') != expected:
        raise ValueError('Primary BAM counts do not match input summary / LIMIT_PAIRS for ' + sample)
    proper_mates = total('properly paired')
    mapped = total('primary mapped')
    if proper_mates % 2 or not 0 <= proper_mates <= mapped <= 2*expected:
        raise ValueError('Inconsistent primary paired-end flags')
    def log_count(text):
        match = re.search(r'^\s*(\d+)\s+\([\d.]+%\)\s+' + re.escape(text), log, re.M)
        if not match:
            raise ValueError('Bowtie2 summary field missing: ' + text)
        return int(match.group(1))
    # Compare Bowtie2 pair counts with the mate counts from samtools flagstat.
    once = log_count('aligned concordantly exactly 1 time')
    multi = log_count('aligned concordantly >1 times')
    if once + multi != proper_mates // 2:
        raise ValueError('Bowtie2 concordant summary disagrees with primary BAM flags')
    # Report concordance per pair and primary mapping per mate.
    proper = proper_mates // 2
    return {
        'sample': sample, 'clean_pairs_in_fastp_table': int(row['clean_pairs']),
        'pairs_processed': expected,
        'concordant_pairs': proper, 'concordant_pair_pct': round(100*proper/expected, 3),
        'concordant_reported_once_pairs': once, 'concordant_reported_multiple_pairs': multi,
        'primary_mapped_mates': mapped, 'primary_mate_alignment_pct': round(100*mapped/(2*expected), 3),
        'nonconcordant_mapped_mates': mapped-proper_mates,
        'primary_unmapped_mates': 2*expected-mapped,
        'secondary_alignment_records': total('secondary'),
        'concordant_pairs_per_million_raw_pairs_full_run_only': round(1e6*proper/int(row['raw_pairs']), 3) if not limit else '',
        'full_run': int(limit == 0),
    }


def main():
    action, *args = sys.argv[1:]
    if action == 'samples':
        table = load_samples(args[0])
        chosen = args[1:] or list(table)
        if len(set(chosen)) != len(chosen) or any(s not in table for s in chosen):
            raise ValueError('Unknown or repeated sample selection')
        print('\n'.join(chosen))
    elif action == 'versions':
        bt = re.search(r'version\s+(\d+)\.(\d+)(?:\.(\d+))?', Path(args[0]).read_text())
        st = re.search(r'samtools\s+(\d+)\.(\d+)', Path(args[1]).read_text())
        if not bt or tuple(int(x or 0) for x in bt.groups()) < (2, 5, 4):
            raise ValueError('Bowtie2 >=2.5.4 required (includes concordant-summary counting fix)')
        if not st or tuple(map(int, st.groups())) < (1, 15):
            raise ValueError('samtools >=1.15 required')
    elif action == 'fasta':
        print(json.dumps(reference_from_fasta(args[0]), indent=2))
    elif action == 'reference':
        print(json.dumps(reference_from_index(args[0]), indent=2))
    elif action == 'fastq':
        print(json.dumps(check_fastq(*args), indent=2))
    elif action == 'sample':
        table, sample, limit, flags, log, output = args
        result = sample_summary(load_samples(table)[sample], sample, int(limit),
                                json.loads(Path(flags).read_text()), Path(log).read_text())
        with open(output, 'x', encoding='utf-8') as handle:
            json.dump(result, handle, indent=2)
            handle.write('\n')
        print('{}: concordant pairs {:.2f}%; mapped primary mates {:.2f}%'.format(
            sample, result['concordant_pair_pct'], result['primary_mate_alignment_pct']))
    elif action == 'aggregate':
        directory, output, *samples = args
        rows = [json.loads((Path(directory)/(s+'.alignment.json')).read_text()) for s in samples]
        with open(output, 'x', encoding='utf-8', newline='') as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
            writer.writeheader()
            writer.writerows(rows)
    else:
        raise ValueError('Unknown action: ' + action)


if __name__ == '__main__':
    main()
