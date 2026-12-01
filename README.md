# ManeSelectBed

ManeSelectBed generates BED files for MANE Select transcripts using GENCODE and NCBI annotations. Each full build produces all nine files for both GRCh37 and GRCh38. The weekly GitHub Actions workflow checks for new GENCODE releases and commits changes to the generated files. It can also fill in missing derived files from the checked-in exon and CDS tables when the release is unchanged.

## Run

Run from the repository root. Set `CURRENT_VERSION` to the version in `release.txt` to enable the same release check as the weekly workflow.

```sh
python real_exact_mane_bed.py
```

Use `--force` to rebuild the full set even when the release is unchanged. To regenerate the four derived files for each assembly using the existing exon and CDS tables without accessing the network, run:

```sh
python real_exact_mane_bed.py --from-bed
```

## Outputs

Each file lives in its assembly directory and has the prefix `Gencode.<assembly>.`.

| Filename suffix | Contents |
| --- | --- |
| `exon.bed` | Full exons for selected transcripts. |
| `cds.bed` | Coding sequence intervals. |
| `utr5.bed` | 5′ UTR intervals. |
| `utr3.bed` | 3′ UTR intervals. |
| `intron.bed` | Gaps between exons in each transcript. |
| `exon.cor.bed` | Legacy exon correction using CDS boundaries where matched. Identical intervals are resolved by numeric RefSeq accession, and remaining overlaps are resolved by truncation. |
| `cnvkit.target.bed` | Legacy four-column target file derived from `exon.cor.bed`. |
| `exon.overlap.bed` | Full exons in BED6 with their original gene and transcript assignments, including overlapping rows. The name field is `symbol\|refseq\|ensembl\|exon_number`. |
| `cnvkit.overlap.target.bed` | Disjoint CDS intervals in BED4. Shared intervals list all their gene symbols in the fourth column, separated by commas. |

The two `overlap` files use zero-based, half-open coordinates. The seven legacy files retain one-based, closed coordinates. The legacy eight-column annotation tables use `#chrom`, `start`, `end`, `location`, `symbol`, `refseq`, `ensembl`, and `strand`.

For hybrid-capture CNVkit analysis, use the assay's bait BED to define coverage bins and use the overlap target file for coding-region annotation.

## Sources

- [GENCODE](https://www.gencodegenes.org/)
- [NCBI MANE](https://www.ncbi.nlm.nih.gov/refseq/MANE/)
