# isamtools annotate

Add read-level tags or named QNAME subsets to a store index or alignment view.

```bash
isamtools annotate [options] <isam-or-store>
```

## Options

- `--from FILE`: input TSV or QNAME list.
- `--from-bam FILE`: in subset mode, stream QNAMEs from SAM/BAM/CRAM records.
- `--subset NAME`: subset mode. Without this, tag mode is used.
- `--description TEXT`: optional subset description.
- `--allow-missing`: skip QNAMEs absent from the target `.isam`.
- `-h, --help`: show command help.

## Tag Format

```text
qname<TAB>TAG:TYPE:VALUE<TAB>TAG:TYPE:VALUE
```

VALUE is the SAM text form: `XN:i:1234`, `XF:f:1.25`, `XS:Z:text`, `XC:A:c`,
`XH:H:1AE3`, and arrays as `XB:B:SUBTYPE,v1,v2,...` with SUBTYPE one of
`cCsSiIf` (for example `XB:B:c,1,-2,3`; `XB:B:i` is an empty array). Values are
checked when annotating: a malformed number, an out-of-range array item or an
unknown array subtype stops `annotate` with an error.

## Subset Format

One QNAME per line.

With `--from-bam`, QNAMEs are read directly from alignment records. Duplicate
QNAMEs are harmless because subset membership is keyed by read id.

## Examples

```bash
isamtools annotate sample.hg38.isam --from tags.tsv
isamtools annotate sample.hg38.isam --subset hifi --from hifi.qnames.txt
isamtools annotate sample.hg38.bam --subset hifi --from-bam sample.hifi.hg38.bam
```
