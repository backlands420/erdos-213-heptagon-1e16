#!/bin/bash
# drive.sh LIST d U0 U1 : compare sieve output with LIST restricted to u in [U0,U1)
cd /tmp/rev213/r16
L=$1; d=$2; U0=$3; U1=$4; tag=w_${d}_${U0}
./sieve $d 2002 10000000000000000 $U0 $U1 2> $tag.err | sort -n > $tag.s
python3 filt.py $L $U0 $U1 > $tag.l
if cmp -s $tag.s $tag.l; then r=SAME; else r=DIFF; fi
echo "d=$d u in [$U0,$U1) width $((U1-U0)): sieve $(wc -l < $tag.s) list $(wc -l < $tag.l) $r"
