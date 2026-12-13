#!/usr/bin/env python3
"""Add FORMAT/GQ from FORMAT/PL using GQ = second-best PL - best PL.

This is the standard phred-scaled genotype-quality definition. Missing or
malformed PL values receive '.', and all other VCF content is preserved.
"""
import argparse
import gzip


def op(path, mode):
    return gzip.open(path, mode, encoding='utf-8') if path.endswith('.gz') else open(path, mode, encoding='utf-8')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--input', required=True)
    ap.add_argument('--output', required=True)
    args = ap.parse_args()
    with op(args.input, 'rt') as src, op(args.output, 'wt') as dst:
        added = False
        for line in src:
            if line.startswith('##'):
                dst.write(line)
                if line.startswith('##FORMAT=') and not added:
                    # Put the derived field next to other FORMAT declarations.
                    pass
                continue
            if line.startswith('#CHROM') and not added:
                dst.write('##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality derived as second-smallest PL minus smallest PL">\n')
                added = True
                dst.write(line)
                continue
            if line.startswith('#'):
                dst.write(line)
                continue
            fields = line.rstrip('\n').split('\t')
            if len(fields) < 10:
                dst.write(line)
                continue
            fmt = fields[8].split(':')
            if 'GQ' not in fmt:
                fmt.append('GQ')
            gq_index = fmt.index('GQ')
            try:
                pl_index = fields[8].split(':').index('PL')
            except ValueError:
                pl_index = -1
            fields[8] = ':'.join(fmt)
            for i in range(9, len(fields)):
                vals = fields[i].split(':')
                while len(vals) <= gq_index:
                    vals.append('.')
                gq = '.'
                if pl_index >= 0 and pl_index < len(vals) and vals[pl_index] not in ('.', ''):
                    try:
                        pls = sorted(int(x) for x in vals[pl_index].split(',') if x != '.')
                        if len(pls) >= 2:
                            gq = str(max(0, min(99, pls[1] - pls[0])))
                    except ValueError:
                        pass
                vals[gq_index] = gq
                fields[i] = ':'.join(vals)
            dst.write('\t'.join(fields) + '\n')


if __name__ == '__main__':
    main()
