#!/bin/bash
cd /tmp/rev213/r16
H=4194304
for spec in "p1.txt 22270" "p2.txt 66810"; do set -- $spec
 while read u; do U1=$((u+H)); [ $U1 -gt 20000000000000001 ] && U1=20000000000000001; ./drive.sh $1 $2 $((u-H)) $U1; done < sel2_$1
done
