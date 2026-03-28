"""
Core bioinformatics logic for DNA sequence analysis.
Handles ORF detection, promoter finding, terminator detection, and Shine-Dalgarno sites.
"""

CODON_TABLE = {
    'TTT': 'F', 'TTC': 'F', 'TTA': 'L', 'TTG': 'L',
    'CTT': 'L', 'CTC': 'L', 'CTA': 'L', 'CTG': 'L',
    'ATT': 'I', 'ATC': 'I', 'ATA': 'I', 'ATG': 'M',
    'GTT': 'V', 'GTC': 'V', 'GTA': 'V', 'GTG': 'V',
    'TCT': 'S', 'TCC': 'S', 'TCA': 'S', 'TCG': 'S',
    'CCT': 'P', 'CCC': 'P', 'CCA': 'P', 'CCG': 'P',
    'ACT': 'T', 'ACC': 'T', 'ACA': 'T', 'ACG': 'T',
    'GCT': 'A', 'GCC': 'A', 'GCA': 'A', 'GCG': 'A',
    'TAT': 'Y', 'TAC': 'Y', 'TAA': '*', 'TAG': '*',
    'CAT': 'H', 'CAC': 'H', 'CAA': 'Q', 'CAG': 'Q',
    'AAT': 'N', 'AAC': 'N', 'AAA': 'K', 'AAG': 'K',
    'GAT': 'D', 'GAC': 'D', 'GAA': 'E', 'GAG': 'E',
    'TGT': 'C', 'TGC': 'C', 'TGA': '*', 'TGG': 'W',
    'CGT': 'R', 'CGC': 'R', 'CGA': 'R', 'CGG': 'R',
    'AGT': 'S', 'AGC': 'S', 'AGA': 'R', 'AGG': 'R',
    'GGT': 'G', 'GGC': 'G', 'GGA': 'G', 'GGG': 'G',
}

COMPLEMENT = {'A': 'T', 'T': 'A', 'G': 'C', 'C': 'G'}

STOP_CODONS = {'TAA', 'TAG', 'TGA'}


def complement_base(base):
    return COMPLEMENT.get(base, base)


def reverse_complement(seq):
    return ''.join(complement_base(b) for b in reversed(seq))


def translate(seq):
    """Translate a DNA sequence to protein, stopping at first stop codon."""
    protein = ''
    for i in range(0, len(seq) - 2, 3):
        codon = seq[i:i + 3]
        aa = CODON_TABLE.get(codon, '?')
        protein += aa
        if aa == '*':
            break
    return protein


def hamming_distance(a, b):
    """Count mismatches between two equal-length strings."""
    return sum(x != y for x, y in zip(a, b))


def find_orfs(seq, strand='+'):
    """Find all ORFs (min 60 nt = 20 aa) in all 3 reading frames."""
    orfs = []
    for frame in range(3):
        in_orf = False
        start = -1
        i = frame
        while i + 2 < len(seq):
            codon = seq[i:i + 3]
            if not in_orf and codon == 'ATG':
                in_orf = True
                start = i
            elif in_orf and codon in STOP_CODONS:
                length = i + 3 - start
                if length >= 60:
                    protein = translate(seq[start:i + 3])
                    orfs.append({
                        'frame': frame + 1,
                        'strand': strand,
                        'start': start,
                        'end': i + 3,
                        'length': length,
                        'aa_length': length // 3 - 1,
                        'protein': protein,
                    })
                in_orf = False
            i += 3
    return orfs


def find_motif(seq, consensus, max_mismatches=0):
    """Find all occurrences of a motif (with allowed mismatches)."""
    hits = []
    motif_len = len(consensus)
    for i in range(len(seq) - motif_len + 1):
        sub = seq[i:i + motif_len]
        mis = hamming_distance(sub, consensus)
        if mis <= max_mismatches:
            hits.append({
                'pos': i,
                'pos_display': i + 1,
                'seq': sub,
                'mismatches': mis,
            })
    return hits


def find_terminators(seq):
    """
    Find Rho-independent terminators: inverted repeat (palindrome) followed by polyT.
    Strategy: search for stem-loop structures (stem 4-12 nt, loop 3-8 nt) + ≥4 T after.
    """
    results = []
    seq_len = len(seq)
    i = 0
    while i < seq_len - 20:
        found = False
        for stem_len in range(4, 13):
            if found:
                break
            stem1 = seq[i:i + stem_len]
            rc_stem1 = reverse_complement(stem1)
            for loop_len in range(3, 9):
                j = i + stem_len + loop_len
                if j + stem_len + 4 > seq_len:
                    continue
                stem2 = seq[j:j + stem_len]
                mis = hamming_distance(stem2, rc_stem1)
                if mis <= 2:
                    after_pos = j + stem_len
                    tail = seq[after_pos:after_pos + 12]
                    t_count = tail.count('T')
                    if t_count >= 4:
                        # Extract polyT run
                        poly_t = ''
                        for ch in tail:
                            if ch == 'T':
                                poly_t += ch
                            else:
                                if len(poly_t) >= 4:
                                    break
                                poly_t = ''
                        if not poly_t:
                            poly_t = 'T' * t_count
                        score = stem_len * 2 - mis + t_count
                        results.append({
                            'pos': i,
                            'pos_display': i + 1,
                            'end': after_pos + len(poly_t),
                            'stem1': stem1,
                            'loop': seq[i + stem_len:j],
                            'stem2': stem2,
                            'poly_t': poly_t,
                            'stem_len': stem_len,
                            'loop_len': loop_len,
                            'mismatches': mis,
                            'score': score,
                        })
                        i += stem_len + loop_len + stem_len - 1
                        found = True
                        break
        i += 1

    # Deduplicate by position bucket
    seen = set()
    unique = []
    for r in results:
        bucket = r['pos'] // 10
        if bucket not in seen:
            seen.add(bucket)
            unique.append(r)

    return sorted(unique, key=lambda x: -x['score'])[:15]


def find_shine_dalgarno(seq):
    """
    Find Shine-Dalgarno sequences (AGGAGG ±1 mismatch) located 7-9 nt upstream of ATG codons.
    """
    # Collect ATG positions
    atg_positions = [i for i in range(len(seq) - 2) if seq[i:i + 3] == 'ATG']
    hits = []
    seen = set()

    for atg_pos in atg_positions:
        for dist in range(7, 10):
            sd_pos = atg_pos - dist - 6
            if sd_pos < 0:
                continue
            sub = seq[sd_pos:sd_pos + 6]
            mis = hamming_distance(sub, 'AGGAGG')
            if mis <= 1:
                key = (sd_pos, atg_pos)
                if key not in seen:
                    seen.add(key)
                    hits.append({
                        'pos': sd_pos,
                        'pos_display': sd_pos + 1,
                        'seq': sub,
                        'atg_pos': atg_pos,
                        'atg_pos_display': atg_pos + 1,
                        'distance': dist,
                        'mismatches': mis,
                        'is_consensus': mis == 0,
                    })
    return hits


def analyze_sequence(raw_seq):
    """
    Master analysis function. Returns a dict with all results.
    """
    seq = raw_seq.upper().replace(' ', '').replace('\n', '').replace('\r', '')

    if len(seq) < 60:
        return {'error': 'Séquence trop courte (minimum 60 nucléotides requis).'}

    # Validate
    invalid = set(seq) - set('ATGC')
    if invalid:
        return {'error': f'Caractères invalides détectés: {", ".join(invalid)}'}

    rc_seq = reverse_complement(seq)

    # 1. ORFs on both strands
    orfs_plus = find_orfs(seq, '+')
    orfs_minus = find_orfs(rc_seq, '-')

    # Adjust minus strand positions to original sequence coordinates
    seq_len = len(seq)
    for o in orfs_minus:
        orig_start = seq_len - o['end']
        orig_end = seq_len - o['start']
        o['orig_start'] = orig_start
        o['orig_end'] = orig_end
        o['orig_start_display'] = orig_start + 1
        o['orig_end_display'] = orig_end

    for o in orfs_plus:
        o['orig_start'] = o['start']
        o['orig_end'] = o['end']
        o['orig_start_display'] = o['start'] + 1
        o['orig_end_display'] = o['end']

    all_orfs = sorted(orfs_plus + orfs_minus, key=lambda x: -x['length'])

    # 2. Best ORF
    best_orf = all_orfs[0] if all_orfs else None

    # Compute score percentage for display
    for o in all_orfs:
        o['score_pct'] = round(o['length'] / seq_len * 100)
        o['mw_kda'] = round(o['aa_length'] * 110 / 1000, 1)

    # 3. Promoters
    box10_hits = find_motif(seq, 'TATAAT', max_mismatches=2)
    box35_hits = find_motif(seq, 'TTGACA', max_mismatches=2)

    promoters = []
    for h35 in box35_hits:
        for h10 in box10_hits:
            spacing = h10['pos'] - (h35['pos'] + 6)
            if 15 <= spacing <= 19:
                promoters.append({
                    'box35': h35,
                    'box10': h10,
                    'spacing': spacing,
                    'is_optimal': 16 <= spacing <= 18,
                })

    # 4. Terminators
    terminators = find_terminators(seq)

    # 5. Shine-Dalgarno
    sd_hits = find_shine_dalgarno(seq)

    # Stats
    stats = {
        'seq_length': seq_len,
        'gc_content': round((seq.count('G') + seq.count('C')) / seq_len * 100, 1),
        'at_content': round((seq.count('A') + seq.count('T')) / seq_len * 100, 1),
        'orf_count': len(all_orfs),
        'orf_plus': len(orfs_plus),
        'orf_minus': len(orfs_minus),
        'longest_orf': all_orfs[0]['length'] if all_orfs else 0,
        'promoter_count': len(promoters),
        'terminator_count': len(terminators),
        'sd_count': len(sd_hits),
        'nt_counts': {
            'A': seq.count('A'),
            'T': seq.count('T'),
            'G': seq.count('G'),
            'C': seq.count('C'),
        }
    }

    return {
        'sequence': seq,
        'seq_length': seq_len,
        'stats': stats,
        'all_orfs': all_orfs,
        'best_orf': best_orf,
        'box10_hits': box10_hits,
        'box35_hits': box35_hits,
        'promoters': promoters,
        'terminators': terminators,
        'sd_hits': sd_hits,
    }
