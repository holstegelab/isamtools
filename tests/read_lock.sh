#!/usr/bin/env bash
# Read-only commands use no LMDB lock file unless asked (--lock / ISAM_LMDB_LOCK=1); writers lock.
set -euo pipefail

cd "$(dirname "$0")/.."
ROOT=$(pwd)
TOOL=${TOOL:-$ROOT/build/isamtools}
[[ -x $TOOL ]] || { echo "built isamtools not found: $TOOL"; exit 1; }
command -v samtools >/dev/null || { echo "samtools is required"; exit 1; }

WORK=$(mktemp -d /tmp/isamtools-read-lock.XXXXXX)
trap 'rm -rf "$WORK"' EXIT

cat > "$WORK/store.sam" <<'SAM'
@HD	VN:1.6	SO:unsorted
@SQ	SN:chrS	LN:1000
r1	0	chrS	1	60	8M	*	0	0	ACGTACGT	FFFFFFFF
r2	0	chrS	20	50	8M	*	0	0	TTTTCCCC	FFFFFFFF
SAM
cat > "$WORK/view.sam" <<'SAM'
@HD	VN:1.6	SO:unsorted
@SQ	SN:chrV	LN:1000
r1	0	chrV	101	30	8M	*	0	0	NNNNNNNN	!!!!!!!!
r2	16	chrV	200	20	8M	*	0	0	NNNNNNNN	!!!!!!!!
SAM
samtools view -bS "$WORK/store.sam" -o "$WORK/store.bam"

# writers create the lock file
"$TOOL" index -o "$WORK/s.ssam" "$WORK/store.bam"
"$TOOL" import "$WORK/view.sam" --store "$WORK/store.bam" --store-index "$WORK/s.ssam" --aln "$WORK/v.isam"
test -f "$WORK/s.ssam-lock"; test -f "$WORK/v.isam-lock"

# readers: no lock file by default, even when none exists yet
rm -f "$WORK/s.ssam-lock" "$WORK/v.isam-lock"
n=$("$TOOL" view -c --store "$WORK/store.bam" --store-index "$WORK/s.ssam" "$WORK/v.isam")
[[ $n == 2 ]] || { echo "unexpected count $n"; exit 1; }
"$TOOL" view --store "$WORK/store.bam" --store-index "$WORK/s.ssam" "$WORK/v.isam" > "$WORK/out.sam"
[[ $(grep -vc '^@' "$WORK/out.sam") == 2 ]]
test ! -e "$WORK/s.ssam-lock" || { echo "reader created s.ssam-lock"; exit 1; }
test ! -e "$WORK/v.isam-lock" || { echo "reader created v.isam-lock"; exit 1; }

# --lock (any position) and ISAM_LMDB_LOCK=1 bring the lock file back
"$TOOL" view --lock -c --store "$WORK/store.bam" --store-index "$WORK/s.ssam" "$WORK/v.isam" > /dev/null
test -f "$WORK/v.isam-lock"   # (-c does not open the .ssam)
rm -f "$WORK/s.ssam-lock" "$WORK/v.isam-lock"
"$TOOL" --lock view -c --store "$WORK/store.bam" --store-index "$WORK/s.ssam" "$WORK/v.isam" > /dev/null
test -f "$WORK/v.isam-lock"
rm -f "$WORK/s.ssam-lock" "$WORK/v.isam-lock"
ISAM_LMDB_LOCK=1 "$TOOL" view -c --store "$WORK/store.bam" --store-index "$WORK/s.ssam" "$WORK/v.isam" > /dev/null
test -f "$WORK/v.isam-lock"

# a reader without lock while another reader holds the env open: both succeed
rm -f "$WORK/s.ssam-lock" "$WORK/v.isam-lock"
for i in 1 2 3 4; do "$TOOL" view -c --store "$WORK/store.bam" --store-index "$WORK/s.ssam" "$WORK/v.isam" > "$WORK/c$i" & done
wait
[[ $(cat "$WORK"/c1 "$WORK"/c2 "$WORK"/c3 "$WORK"/c4 | sort -u) == 2 ]]
echo "read_lock: OK"
