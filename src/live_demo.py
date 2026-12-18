"""Interactive COX1 experiments. All calculations are separate from saved results."""
import math
import os
import subprocess
import tempfile
from pathlib import Path

from src.study import choices, inventory

from src.blast_comparison import (BLAST_ENVIRONMENT, BLAST_OPTIONS, OUTFMT_FIELDS,
                                  parse_blast_tsv, resolve_blast_executable, select_best_hsp)
from src.alignment_experiments import SCENARIOS
from src.data_preparation import gc_content_percent, nucleotide_counts
from src.difference_analysis import find_differences, summarize_differences
from src.sequence_alignment import align_sequences, aligned_sequences, calculate_alignment_metrics


def records():
    return inventory()[1]


def parameters(body):
    if not isinstance(body, dict):
        raise ValueError('Expected a form.')
    def number(field, low, high):
        n = body.get(field)
        if type(n) not in (int, float) or not low <= n <= high or not math.isfinite(n):
            raise ValueError(f'{field.capitalize()} must be between {low} and {high}.')
        return n

    a,b = body.get('a'),body.get('b')
    if not all(isinstance(k,str) and k in records() for k in (a,b)) or a == b:
        raise ValueError('Select two different samples.')
    window = body.get('window')
    if window not in ('full','651','1500'):
        raise ValueError('Choose a valid COX1 region.')
    word = number('word',4,100)
    if int(word) != word:
        raise ValueError('Word size must be a whole number.')
    return dict(a=a,b=b,window=window,match=number('match',0.01,100),
                mismatch=number('mismatch',-100,0),gap=number('gap',-100,-0.01),
                word=int(word),evalue=number('evalue',1e-300,1e6))


def region(seq, window):
    return seq if window == 'full' else seq[:int(window)]


def blast_pair(x,y,word,evalue):
    options = BLAST_OPTIONS.copy()
    for key,value in [('-word_size',word),('-evalue',evalue)]:
        options[options.index(key)+1] = str(value)
    with tempfile.TemporaryDirectory() as temp:
        subject = Path(temp)/'subject.fa'
        out = Path(temp)/'hits.tsv'
        subject.write_text('>subject\n'+y+'\n', encoding='ascii')
        result = subprocess.run([str(resolve_blast_executable()),*options,'-query','-',
                                 '-subject',str(subject),'-out',str(out),
                                 '-outfmt','6 '+' '.join(OUTFMT_FIELDS)],
                                input='>query\n'+x+'\n', capture_output=True, encoding='utf-8', errors='replace',
                                timeout=20, env={**os.environ,**BLAST_ENVIRONMENT})
        if result.returncode:
            raise ValueError(result.stderr.strip()[-350:] or 'BLASTn failed.')
        hits = parse_blast_tsv(out,len(x),len(y))
    best = select_best_hsp(hits)
    return sorted(hits,key=lambda h:(h is not best,-h['bit_score'],h['evalue']))


def describe_input(key, sequence):
    return dict(id=key, group=records()[key][0], length=len(sequence),
                counts=nucleotide_counts(sequence), gc=gc_content_percent(sequence))


def compare(body):
    """Use the same two input intervals in every view, including the gap sweep."""
    p = parameters(body)
    a, b = p['a'], p['b']
    x, y = [region(records()[key][1], p['window']) for key in (a, b)]
    options = dict(zip(BLAST_OPTIONS[::2], BLAST_OPTIONS[1::2]))
    options.update({'-word_size': p['word'], '-evalue': p['evalue']})
    result = dict(settings=p, inputs=[describe_input(a, x), describe_input(b, y)],
                  blastOptions=options, experiments=[], differences=[])
    gaps = sorted({score for _, score in SCENARIOS} | {p['gap']}, reverse=True)
    for mode in ('global', 'local'):
        for gap in gaps:
            aln, aligner = align_sequences(x, y, mode, p['match'], p['mismatch'], gap, gap)
            metrics = calculate_alignment_metrics(aln, a, b, mode, aligner.algorithm)
            result['experiments'].append(dict(gap=gap, **metrics))
            if gap == p['gap']:
                query, subject = aligned_sequences(aln)
                changes = find_differences(query, subject, a, b, mode,
                                           metrics['query_start'], metrics['subject_start'])
                result['differences'].extend(changes)
                result[mode] = dict(metrics, Query=query, Subject=subject,
                                    summary=summarize_differences(changes, a, b, mode))
    try:
        result['hits'] = blast_pair(x, y, p['word'], p['evalue'])
        for hit in result['hits']:
            hit.update(query_id=a, subject_id=b)
    except (ValueError, OSError, subprocess.TimeoutExpired) as exc:
        result.update(hits=[], blastError=str(exc))
    return result


def experiment_sweeps(body):
    """Vary one input per trial. Reuse the baseline BLAST run across sweeps."""
    p = parameters(body)
    a, b = p['a'], p['b']
    full_x, full_y = records()[a][1], records()[b][1]
    blast_cache = {}

    def trial(window, word, evalue):
        x, y = region(full_x, window), region(full_y, window)
        key = (window, word, evalue)
        if key not in blast_cache:
            try:
                hits = blast_pair(x, y, word, evalue)
                best = hits[0] if hits else {}
                blast_cache[key] = dict(
                    hsps=len(hits), shortest=min((h['alignment_length'] for h in hits), default=None),
                    top_length=best.get('alignment_length'), bit_score=best.get('bit_score'),
                    top_identity=best.get('identity_percent'), top_evalue=best.get('evalue'),
                    coverage=best.get('query_coverage_percent'), error='')
            except (ValueError, OSError, subprocess.TimeoutExpired) as exc:
                blast_cache[key] = dict(hsps=None, shortest=None, top_length=None,
                                        bit_score=None, top_identity=None, top_evalue=None,
                                        coverage=None, error=str(exc))
        return dict(window=window, word=word, evalue=evalue, query_length=len(x),
                    subject_length=len(y), **blast_cache[key])

    words = sorted({4, 7, 11, 17, 28, p['word']})
    thresholds = sorted({10, 1, 0.1, 0.001, 1e-10, p['evalue']}, reverse=True)
    trials = dict(word=[trial(p['window'], w, p['evalue']) for w in words],
                  evalue=[trial(p['window'], p['word'], e) for e in thresholds], window=[])
    for window in ('651', '1500', 'full'):
        x, y = region(full_x, window), region(full_y, window)
        row = trial(window, p['word'], p['evalue'])
        for mode in ('global', 'local'):
            aln, aligner = align_sequences(x, y, mode, p['match'], p['mismatch'], p['gap'], p['gap'])
            row[mode] = calculate_alignment_metrics(aln, a, b, mode, aligner.algorithm)
        trials['window'].append(row)
    return trials
