#!/usr/bin/env bash
# read_tag text values (all lengths, B arrays), placed unmapped POS, --version.
set -euo pipefail

cd "$(dirname "$0")/.."
ROOT=$(pwd)
TOOL=${TOOL:-$ROOT/build/isamtools}
[[ -x $TOOL ]] || { echo "built isamtools not found: $TOOL"; exit 1; }
command -v samtools >/dev/null || { echo "samtools is required"; exit 1; }

WORK=$(mktemp -d /tmp/isamtools-item3.XXXXXX)
trap 'rm -rf "$WORK"' EXIT
fail() { echo "item3: FAIL: $*"; exit 1; }

# --version
"$TOOL" --version > "$WORK/version"
grep -q '^isamtools ' "$WORK/version" || fail "--version has no isamtools line"
grep -q '^htslib ' "$WORK/version" || fail "--version has no htslib line"
grep -q '^lmdb ' "$WORK/version" || fail "--version has no lmdb line"

# r1/r2 a pair: r2 is unmapped, placed at its mate's position (chr 1, POS 101 in the view).
cat > "$WORK/store.sam" <<'SAM'
@HD	VN:1.6	SO:unsorted
@SQ	SN:chrS	LN:1000
r1	73	chrS	1	60	8M	=	1	0	ACGTACGT	FFFFFFFF
r2	133	chrS	1	0	*	=	1	0	TTTTCCCC	FFFFFFFF
SAM
cat > "$WORK/view.sam" <<'SAM'
@HD	VN:1.6	SO:unsorted
@SQ	SN:chrV	LN:1000
r1	73	chrV	101	30	8M	=	101	0	NNNNNNNN	!!!!!!!!
r2	133	chrV	101	0	*	=	101	0	NNNNNNNN	!!!!!!!!
SAM
samtools view -bS "$WORK/store.sam" -o "$WORK/store.bam"
"$TOOL" index -o "$WORK/s.ssam" "$WORK/store.bam"
"$TOOL" import "$WORK/view.sam" --store "$WORK/store.bam" --store-index "$WORK/s.ssam" --aln "$WORK/v.isam"
V=(--store "$WORK/store.bam" --store-index "$WORK/s.ssam" "$WORK/v.isam")

# placed unmapped record keeps RNAME and POS
"$TOOL" view "${V[@]}" > "$WORK/out.sam"
awk -F'\t' '$1=="r2" && !/^@/ {print $3, $4}' "$WORK/out.sam" > "$WORK/r2pos"
[[ $(cat "$WORK/r2pos") == "chrV 101" ]] || fail "placed unmapped r2 at '$(cat "$WORK/r2pos")', want 'chrV 101'"
# check input: the view records with the store's SEQ/QUAL, as view reconstructs them
sed -e 's/^r1\(\t.*\t\)NNNNNNNN\t!!!!!!!!$/r1\1ACGTACGT\tFFFFFFFF/' \
    -e 's/^r2\(\t.*\t\)NNNNNNNN\t!!!!!!!!$/r2\1TTTTCCCC\tFFFFFFFF/' "$WORK/view.sam" > "$WORK/check.sam"
"$TOOL" check --view "$WORK/v.isam" --store "$WORK/store.bam" --store-index "$WORK/s.ssam" "$WORK/check.sam" \
    > "$WORK/check.log" 2>&1 || { cat "$WORK/check.log"; fail "check rejects the placed unmapped bundle"; }

# read_tag text values of 1, 2, 4 and other lengths, floats, and B arrays
printf 'r1\tX1:i:1234\tX2:i:12\tX3:i:7\tX4:i:-5\tX5:f:1.25\tX6:Z:abcd\tX7:B:c,1,-2,3\tX8:B:S,65535,0\tX9:B:f,0.5,-1.5\tXA:B:i\tXB:i:4294967295\n' \
    > "$WORK/tags.tsv"
"$TOOL" annotate --from "$WORK/tags.tsv" "$WORK/v.isam" 2> /dev/null
"$TOOL" view "${V[@]}" | awk -F'\t' '$1=="r1"' | tr '\t' '\n' | grep '^X' | sort > "$WORK/tags.out"
cat > "$WORK/tags.want" <<'TAGS'
X1:i:1234
X2:i:12
X3:i:7
X4:i:-5
X5:f:1.25
X6:Z:abcd
X7:B:c,1,-2,3
X8:B:S,65535,0
X9:B:f,0.5,-1.5
XA:B:i
XB:i:4294967295
TAGS
diff "$WORK/tags.want" "$WORK/tags.out" || fail "read_tag values differ (want vs got above)"

# bad annotation values fail at annotate time
for bad in 'Y1:i:12x' 'Y2:B:q,1' 'Y3:B:c,300' 'Y4:f:' 'Y5:i:99999999999'; do
    printf 'r1\t%s\n' "$bad" > "$WORK/bad.tsv"
    if "$TOOL" annotate --from "$WORK/bad.tsv" "$WORK/v.isam" 2> /dev/null; then
        fail "annotate accepted bad value '$bad'"
    fi
done
"$TOOL" view "${V[@]}" > /dev/null || fail "view broken after rejected annotations"

echo "item3: OK"
