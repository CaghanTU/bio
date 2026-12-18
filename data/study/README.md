# COX1 data in the live demo

[Jackson & Nijman (2020)](https://pubmed.ncbi.nlm.nih.gov/33196455/) list mitochondrial genomes in [Supplementary Material 1](https://www.isita-org.com/jass/Contents/2020vol98/Jackson/Jackson2020_SupplementaryMaterial.pdf). We use a three-species subset. The authors report approximate gene windows on page 8. Our comparisons use each record's annotated COI/COX1 coding region or its first 651 or 1,500 bases. The alignment results are our own.

| Species | Distinct COX1 sequences | Initially selected | Supplement page |
|---|---:|---|---:|
| Human | 11 | AP008299.1 | 6 |
| Chimpanzee | 73 | HM068570.1 | 1 |
| Western gorilla | 3 | KF914214.1 | 5 |

The 209 source records in scope comprise 30 human, 174 chimpanzee and 5 western gorilla genomes. Four have ambiguous bases, two lack a matching annotated CDS and one has an uncertain boundary. Of 202 eligible records, 115 repeat a full COX1 sequence already present. We keep the first eligible accession in publication order per distinct full COX1 sequence. Different accessions may have identical shorter prefixes. Only three distinct western gorilla sequences remain.

## Checking a selection

In **Literature vs. our results**, hover over a page and row link or focus it with the keyboard to preview the highlighted source row. Each selected accession links to the NCBI nucleotide record and the corresponding page in the offline supplement. Row numbers count accession entries on that page starting at one. The yellow highlight is added by the app. The accessions and mitochondrial lengths in the supplement agree with all 87 retained records. The paper omits sequence version suffixes and RefSeq underscores. Nine NCBI record dates differ from the dates printed in the paper. These dates are kept separately in `records.csv`.

- `Jackson2020_SupplementaryMaterial.pdf` is the publisher download. `supplement.csv` indexes all 279 accessions in PDF order and stores row locations in PDF points. The six page images show the original table columns at three pixels per point. The app displays the area around the selected row.
- `nuccore.gb.gz` and `protein.fasta.gz` contain offline NCBI nucleotide and protein snapshots. The app checks the species, coordinates, DNA alphabet and translation against the CDS annotation and linked protein. For annotated incomplete stops it adds two A bases only during the protein check. Alignment inputs retain the original DNA.
- `records.csv` and `COX1.fasta` contain the 87 selectable records. Run `python -m src.study` in the project root to regenerate them.
