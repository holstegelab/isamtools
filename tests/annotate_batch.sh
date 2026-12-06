#!/usr/bin/env bash
# annotate writes in batched LMDB transactions (one per ISAM_ANNOTATE_BATCH rows), not one per tag.
set -euo pipefail

cd "$(dirname "$0")/.."
ROOT=$(pwd)
TOOL=${TOOL:-$ROOT/build/isamtools}
[[ -x $TOOL ]] || { echo "built isamtools not found: $TOOL"; exit 1; }
command -v samtools >/dev/null || { echo "samtools is required"; exit 1; }

WORK=$(mktemp -d /tmp/isamtools-annotate-batch.XXXXXX)
trap 'rm -rf "$WORK"' EXIT

N=1200
{
  printf '@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chrS\tLN:100000\n'
  for i in $(seq 1 $N); do printf 'r%d\t0\tchrS\t%d\t60\t8M\t*\t0\t0\tACGTACGT\tFFFFFFFF\n' $i $i; done
} > "$WORK/store.sam"
{
  printf '@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chrV\tLN:100000\n'
  for i in $(seq 1 $N); do printf 'r%d\t0\tchrV\t%d\t30\t8M\t*\t0\t0\tNNNNNNNN\t!!!!!!!!\n' $i $((i + 100)); done
} > "$WORK/view.sam"
samtools view -bS "$WORK/store.sam" -o "$WORK/store.bam"
"$TOOL" index -o "$WORK/s.ssam" "$WORK/store.bam" 2>/dev/null
"$TOOL" import "$WORK/view.sam" --store "$WORK/store.bam" --store-index "$WORK/s.ssam" --aln "$WORK/v.isam" 2>/dev/null

for i in $(seq 1 $N); do printf 'r%d\tHP:i:%d\tPS:i:7\n' $i $(( i % 2 + 1 )); done > "$WORK/tags.tsv"
printf 'missing_read\tHP:i:1\n' >> "$WORK/tags.tsv"
ISAM_ANNOTATE_BATCH=500 "$TOOL" annotate "$WORK/v.isam" --from "$WORK/tags.tsv" --allow-missing 2> "$WORK/tags.log"
grep -q "1200 rows, 2400 tags, 1 missing" "$WORK/tags.log" || { cat "$WORK/tags.log"; echo "FAIL: tag counts"; exit 1; }
# 1200 rows / 500 per batch -> commits after rows 500 and 1000, plus the final one
grep -q "3 write transaction(s)" "$WORK/tags.log" || { cat "$WORK/tags.log"; echo "FAIL: expected 3 transactions"; exit 1; }

# every tag landed (first, batch boundary, last)
for r in r1 r500 r501 r1200; do
  line=$("$TOOL" view "$WORK/v.isam" 2>/dev/null | awk -v r=$r '$1 == r')
  [[ $line == *"HP:i:"* && $line == *"PS:i:7"* ]] || { echo "FAIL: tags missing on $r: $line"; exit 1; }
done

# subset mode batches too
cut -f1 "$WORK/tags.tsv" | head -n $N > "$WORK/subset.txt"
ISAM_ANNOTATE_BATCH=500 "$TOOL" annotate "$WORK/v.isam" --subset keep --from "$WORK/subset.txt" 2> "$WORK/subset.log"
grep -q "added 1200 new" "$WORK/subset.log" && grep -q "3 write transaction(s)" "$WORK/subset.log" \
  || { cat "$WORK/subset.log"; echo "FAIL: subset batching"; exit 1; }

# default batch: one transaction for a small file
"$TOOL" annotate "$WORK/v.isam" --from "$WORK/tags.tsv" --allow-missing 2> "$WORK/default.log"
grep -q "1 write transaction(s)" "$WORK/default.log" || { cat "$WORK/default.log"; echo "FAIL: default batching"; exit 1; }

echo "annotate_batch: OK"
