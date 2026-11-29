#!/usr/bin/env python3
"""Warn when known sample codes suggest a pool without demultiplexing configured.

This read-only preflight uses exact matches to a supplied sequence/sample TSV.
Several sequences may identify one sample. It never alters reads, infers sample
names, corrects barcodes or changes STAR settings. Exit status remains zero for
warnings; malformed inputs and configuration errors return nonzero.
"""
import argparse
import collections
import gzip
import hashlib
import json
import sys
from pathlib import Path


def read_map(path):
    mapping = {}
    length = None
    with open(path) as f:
        for number, line in enumerate(f, 1):
            fields = line.strip().split()
            if not fields or fields[0].startswith('#'):
                continue
            if fields[0] in ('barcode', 'sequence', 'round1_sequence') and len(fields) >= 2 and fields[1] == 'sample':
                continue
            if len(fields) < 2:
                raise ValueError(f'{path}:{number}: expected sequence and sample')
            sequence, sample = fields[:2]
            if not sequence or set(sequence) - set('ACGT'):
                raise ValueError(f'{path}:{number}: sample code must contain only ACGT')
            if length is None:
                length = len(sequence)
            if len(sequence) != length:
                raise ValueError(f'{path}:{number}: inconsistent sample-code length')
            if sequence in mapping and mapping[sequence] != sample:
                raise ValueError(f'{path}:{number}: sample code has conflicting sample labels')
            mapping[sequence] = sample
    if not mapping:
        raise ValueError('sample map is empty')
    return mapping, length


def fastq_records(path, limit):
    with open(path, 'rb') as f:
        compressed = f.read(2) == b'\x1f\x8b'
    opener = gzip.open if compressed else open
    with opener(path, 'rt') as f:
        for i in range(limit):
            header = f.readline()
            if not header:
                return
            sequence, plus, quality = [f.readline().rstrip('\r\n') for _ in range(3)]
            if not header.startswith('@') or not plus.startswith('+') or len(sequence) != len(quality):
                raise ValueError(f'{path}: malformed FASTQ record {i+1}')
            yield sequence


def assess(path, mapping, code_length, offset, sample_reads, min_reads,
           min_compatible_fraction, single_sample_fraction, demultiplex_configured):
    counts = collections.Counter()
    observed_codes = set()
    sampled = short = 0
    for sequence in fastq_records(path, sample_reads):
        sampled += 1
        if len(sequence) < offset + code_length:
            short += 1
            continue
        code = sequence[offset:offset+code_length]
        if code in mapping:
            counts[mapping[code]] += 1
            observed_codes.add(code)
    compatible = sum(counts.values())
    compatible_fraction = compatible / sampled if sampled else 0.0
    dominant_sample, dominant_count = counts.most_common(1)[0] if counts else (None, 0)
    dominant_fraction = dominant_count / compatible if compatible else None
    if sampled < min_reads:
        classification = 'insufficient_reads'
    elif compatible == 0 or compatible_fraction < min_compatible_fraction:
        classification = 'insufficient_compatible_codes'
    elif dominant_fraction >= single_sample_fraction:
        classification = 'single_sample_dominant'
    else:
        classification = 'multiple_sample_groups'
    warning = classification == 'multiple_sample_groups' and not demultiplex_configured
    return {
        'fastq': str(Path(path).resolve()), 'reads_sampled': sampled, 'reads_too_short': short,
        'compatible_reads': compatible, 'compatible_fraction': compatible_fraction,
        'observed_sample_codes': len(observed_codes), 'sample_counts': dict(sorted(counts.items())),
        'dominant_sample': dominant_sample, 'dominant_fraction_of_compatible': dominant_fraction,
        'classification': classification, 'demultiplex_configured': demultiplex_configured,
        'warning': warning,
        'message': ('Known sample codes indicate multiple sample groups, but demultiplexing is not configured. '
                    'Check the sample map and intended processing mode. Reads and processing settings were not changed.') if warning else None,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fastq', required=True, help='Barcode-bearing FASTQ; plain or gzip')
    parser.add_argument('--sample-map', required=True, help='TSV: sequence and sample, optional header; multiple codes per sample allowed')
    parser.add_argument('--barcode-offset', required=True, type=int, help='Zero-based position of the sample-associated barcode')
    parser.add_argument('--sample-reads', type=int, default=10000)
    parser.add_argument('--min-reads', type=int, default=1000)
    parser.add_argument('--min-compatible-fraction', type=float, default=0.50)
    parser.add_argument('--single-sample-fraction', type=float, default=0.95)
    parser.add_argument('--demultiplex-configured', action='store_true', help='Report evidence but suppress the missing-configuration warning')
    parser.add_argument('--json-out', help='Also write the JSON report here')
    args = parser.parse_args()
    if args.barcode_offset < 0 or args.sample_reads <= 0 or args.min_reads <= 0:
        parser.error('offset must be nonnegative; read limits must be positive')
    if not 0 < args.min_compatible_fraction <= 1 or not .5 < args.single_sample_fraction <= 1:
        parser.error('compatible fraction must be in (0,1]; single-sample fraction in (0.5,1]')
    try:
        mapping, code_length = read_map(args.sample_map)
        report = assess(args.fastq, mapping, code_length, args.barcode_offset, args.sample_reads,
                        args.min_reads, args.min_compatible_fraction, args.single_sample_fraction,
                        args.demultiplex_configured)
    except (OSError, ValueError, EOFError) as e:
        parser.error(str(e))
    report.update(schema='sample-multiplexing-preflight-v1', parameters=vars(args), code_length=code_length,
                  sample_map_sha256=hashlib.sha256(Path(args.sample_map).read_bytes()).hexdigest(),
                  matching='exact sample codes only; dominant fraction uses compatible reads as denominator',
                  sampling='first N records; not random; a negative result is limited to the supplied map and sampled records')
    encoded = json.dumps(report, indent=2) + '\n'
    if args.json_out:
        Path(args.json_out).write_text(encoded)
    sys.stdout.write(encoded)
    if report['warning']:
        print(f"WARNING: {report['message']} Compatible={report['compatible_fraction']:.1%}; "
              f"largest sample group={report['dominant_fraction_of_compatible']:.1%}.", file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())
