#!/usr/bin/env python3
# ----------------------------------------------------------------------
# File     : junctions_from_sam.py
# Version  : 1.0.0
# Date     : 2026-12-01
# Authors  : Katharina E. Hayer (katharinaehayer@gmail.com) and Claude
#            (Anthropic), co-created
# ----------------------------------------------------------------------
# Tabulates splice junctions from SAM records on stdin and says which of them
# join the unannotated Trbv31-Ephb6 block to Ephb6.  A junction from inside
# the block into an Ephb6 exon means the block is an unannotated 5-prime part
# of Ephb6 (an upstream promoter or exon), not an independent transcript.
#
# Usage:
#   samtools view sample.bam chr6:41560000-41625000 | \
#       python junctions_from_sam.py [--block 41566000-41602600] \
#                                    [--gene 41605482-41620509] [--min 2]
# ASCII-only source.
from __future__ import print_function

import argparse
import re
import sys
from collections import Counter

ap = argparse.ArgumentParser()
ap.add_argument('--block', default='41566000-41602600')
ap.add_argument('--gene', default='41605482-41620509', help='Ephb6 span (mm10); check against S1')
ap.add_argument('--min', type=int, default=2, help='report junctions with at least this many reads')
a = ap.parse_args()
b0, b1 = [int(x) for x in a.block.split('-')]
g0, g1 = [int(x) for x in a.gene.split('-')]

junc = Counter()
n_reads = n_spliced = 0
for line in sys.stdin:
    if line.startswith('@'):
        continue
    f = line.split('\t', 7)
    if len(f) < 6 or f[5] == '*':
        continue
    n_reads += 1
    pos = int(f[3]) - 1
    if 'N' not in f[5]:
        continue
    n_spliced += 1
    for n, op in re.findall(r'(\d+)([MIDNSHP=X])', f[5]):
        n = int(n)
        if op == 'N':
            junc[(pos, pos + n)] += 1
        if op in 'MDN=X':
            pos += n


def where(x):
    if b0 <= x < b1:
        return 'block'
    if g0 <= x < g1:
        return 'Ephb6'
    return 'other'


print('reads %d, spliced %d, distinct junctions %d' % (n_reads, n_spliced, len(junc)))
link = sum(c for (d, acc), c in junc.items() if {where(d), where(acc)} == {'block', 'Ephb6'})
within = sum(c for (d, acc), c in junc.items() if where(d) == where(acc) == 'block')
print('reads joining the block to Ephb6 : %d' % link)
print('reads spliced within the block   : %d' % within)
print('\n%-12s %-12s %8s  %s' % ('donor', 'acceptor', 'reads', 'joins'))
for (d, acc), c in sorted(junc.items(), key=lambda kv: -kv[1]):
    if c >= a.min:
        print('%-12d %-12d %8d  %s -> %s' % (d, acc, c, where(d), where(acc)))
