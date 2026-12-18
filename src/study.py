"""COX1 inventory derived from Jackson & Nijman (2020), supplementary table 1."""
import csv
import gzip
from collections import Counter
from functools import lru_cache
from pathlib import Path

from Bio import SeqIO
from Bio.SeqFeature import ExactPosition

ROOT = Path(__file__).resolve().parents[1] / 'data' / 'study'
SPECIES = {'human': 'Homo sapiens', 'chimpanzee': 'Pan troglodytes', 'gorilla': 'Gorilla gorilla'}


def inspect_record(record, group, proteins):
    organism = record.annotations['organism']
    if ' '.join(organism.split()[:2]) != SPECIES[group]:
        raise ValueError(f'Unexpected organism for {record.id}')
    row = dict(id=record.id, group=group, organism=organism, gene='', start='', end='',
               length='', protein='', stop='', status='', representative='')
    features = {kind: [f for f in record.features if f.type == kind and
                       f.qualifiers.get('gene', [''])[0] in ('COI', 'COX1')]
                for kind in ('gene', 'CDS')}
    if any(len(v) != 1 for v in features.values()):
        row['status'] = 'Missing unique COI/COX1 gene or CDS'
        return row, None
    gene, cds = features['gene'][0], features['CDS'][0]
    pos, q = cds.location, cds.qualifiers
    if (pos != gene.location or pos.strand != 1 or len(pos.parts) != 1 or
            q['gene'] != gene.qualifiers['gene'] or q.get('transl_table') != ['2'] or
            q.get('codon_start', ['1']) != ['1']):
        raise ValueError(f'Inconsistent mitochondrial annotation for {record.id}')
    if not all(isinstance(x, ExactPosition) for x in (pos.start, pos.end)):
        row['status'] = 'Uncertain CDS boundary'
        return row, None
    seq = cds.extract(record.seq)
    pid = q['protein_id'][0]
    row.update(gene=q['gene'][0], start=int(pos.start)+1, end=int(pos.end),
               length=len(seq), protein=pid)
    if set(seq) - set('ACGT'):
        row['status'] = 'Ambiguous DNA'
        return row, None
    # For annotated incomplete stops, complete the stop for translation only.
    coding = seq
    row['stop'] = 'complete'
    if len(seq) % 3:
        if (len(seq) % 3 != 1 or seq[-1] != 'T' or
                q.get('transl_except') != [f'(pos:{pos.end},aa:TERM)']):
            raise ValueError(f'Unexpected incomplete stop for {record.id}')
        coding = seq + 'AA'
        row['stop'] = 'annotated incomplete stop'
    protein = str(coding.translate(table=2, cds=True))
    if len(seq) < 1500 or protein != q['translation'][0] or protein != str(proteins[pid].seq):
        raise ValueError(f'COX1 protein mismatch for {record.id}')
    row['status'] = 'matched'
    return row, str(seq)


@lru_cache(maxsize=1)
def inventory():
    with (ROOT/'supplement.csv').open(encoding='ascii', newline='') as stream:
        published = {}
        for entry in csv.DictReader(stream):
            key = entry['published_id']
            if key.startswith('NC'):
                key = 'NC_' + key[2:]
            for field in ('page', 'page_row', 'genome_bp'):
                entry[field] = int(entry[field])
            for field in ('row_top', 'row_bottom', 'excerpt_top'):
                entry[field] = float(entry[field])
            if key in published or not (1 <= entry['page'] <= 6):
                raise ValueError(f'Invalid supplement entry for {key}')
            published[key] = entry
    ids = list(published)
    if len(ids) != len(set(ids)) or len(ids) != 279:
        raise ValueError('Unexpected publication inventory')
    groups = {'human': ids[247:277], 'chimpanzee': ids[:174], 'gorilla': ids[217:222]}
    with gzip.open(ROOT/'protein.fasta.gz', 'rt', encoding='ascii') as stream:
        proteins = SeqIO.to_dict(SeqIO.parse(stream, 'fasta'))
    with gzip.open(ROOT/'nuccore.gb.gz', 'rt', encoding='utf8') as stream:
        sources = SeqIO.to_dict(SeqIO.parse(stream, 'genbank'), key_function=lambda r: r.id.split('.')[0])
    if set(sources) != {key for group in groups.values() for key in group}:
        raise ValueError('Source accessions disagree with the publication')
    rows, catalog, seen = [], {}, {}
    for group, keys in groups.items():
        for key in keys:
            record = sources[key]
            row, dna = inspect_record(record, group, proteins)
            entry = published[key]
            if len(record) != entry['genome_bp']:
                raise ValueError(f'Genome length disagrees with the publication for {key}')
            row.update(entry, date=record.annotations['date'],
                       source=f'https://www.ncbi.nlm.nih.gov/nuccore/{record.id}',
                       supplement='https://www.isita-org.com/jass/Contents/2020vol98/Jackson/'
                                  f"Jackson2020_SupplementaryMaterial.pdf#page={entry['page']}")
            rows.append(row)
            if dna is None:
                continue
            representative = seen.setdefault(dna, row['id'])
            row['representative'] = representative
            if representative == row['id']:
                catalog[representative] = (group, dna)
            elif catalog[representative][0] != group:
                raise ValueError('Conflicting organism labels on identical sequences')
    if (Counter(g for g, _ in catalog.values()) != dict(human=11, chimpanzee=73, gorilla=3)
            or sum(r['status'] == 'matched' for r in rows) != 202):
        raise ValueError('COX1 inventory differs from the checked release')
    return rows, catalog


def choices():
    rows, catalog = inventory()
    return [r.copy() for r in rows if r['id'] in catalog]


if __name__ == '__main__':
    rows, catalog = choices(), inventory()[1]
    with (ROOT/'records.csv').open('w', encoding='utf8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    with (ROOT/'COX1.fasta').open('w', encoding='ascii') as stream:
        for accession, (group, seq) in catalog.items():
            stream.write(f'>{accession} {SPECIES[group]} COX1\n{seq}\n')
    print(Counter(r['status'] for r in rows))
    print(Counter(g for g, seq in catalog.values()))
