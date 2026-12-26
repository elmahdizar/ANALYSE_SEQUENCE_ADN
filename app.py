
from flask import Flask, render_template, request, Response
import csv
import io

app = Flask(__name__)

STOP = {'TAA', 'TAG', 'TGA'}
COMP = str.maketrans('ATCG', 'TAGC')

# Motifs Shine-Dalgarno, du plus fort au plus faible
SD_MOTIFS = [
    'AGGAGG', 'GGAGG', 'AGGAG', 'GGGGG',
    'GAGG', 'GGAG', 'AGGA', 'GGGG'
]

# PARAMETRES PAR DEFAUT BIAM 2026-2027
DEFAULTS = {
    'min_aa': 30,
    'mismatch': 1,
    'alt_starts': 1,
    'prom_min': 15,
    'prom_max': 19,
    'sd_min': 7,
    'sd_max': 9,
}

# Parametres des terminateurs rho-independants
TERM_DEFAULTS = {
    'stem_min': 5,
    'stem_max': 12,
    'loop_min': 3,
    'loop_max': 8,
    'polyT_min': 4,
}

EXAMPLE_SEQUENCE = (
    "TTGACAGCTAGCTCAGTCCTAGGTATAATGCTAGCAGGAGGTAACAT"
    "ATG" + "GCTAAAGAA" * 12 + "TAA"
    "AAGCCCGCCGAAAGGCGGGCTTTTTTTT"
)


# 1. Nettoyage de la sequence
def clean(raw):
    lines = [
        l for l in raw.splitlines()
        if not l.lstrip().startswith('>')
    ]
    return ''.join(''.join(lines).split()).upper()


# 2. Complement inverse
def rev(sequence):
    return sequence.translate(COMP)[::-1]


# 3. Coordonnees sur le brin original
def coords(start, end, n, strand):
    if strand == '-':
        return n - end + 1, n - start + 1
    return start, end


# 4. Recherche de motifs avec differences
def hits(x, motif, mismatch):
    size = len(motif)

    for i in range(len(x) - size + 1):
        diff = sum(
            a != b for a, b in zip(x[i:i + size], motif)
        )

        if diff <= mismatch:
            yield i, diff


# 5. Garder les meilleurs candidats sans chevauchement
def best_only(candidates):
    kept = []

    for _, item in sorted(candidates, key=lambda c: c[0]):
        if not any(
            k['strand'] == item['strand']
            and item['start'] <= k['end']
            and k['start'] <= item['end']
            for k in kept
        ):
            kept.append(item)

    return sorted(kept, key=lambda k: k['start'])


# 6. Recherche des ORF
def find_orfs(x, strand, min_aa, starts):
    n = len(x)

    for frame in range(3):
        first = None

        for i in range(frame, n - 2, 3):
            codon = x[i:i + 3]

            if first is None and codon in starts:
                first = i

            elif first is not None and codon in STOP:
                aa = (i - first) // 3

                if aa >= min_aa:
                    start, end = coords(
                        first + 1, i + 3, n, strand
                    )

                    yield first, {
                        'strand': strand,
                        'frame': f'{strand}{frame + 1}',
                        'start': start,
                        'end': end,
                        'nt': i + 3 - first,
                        'aa': aa,
                        'start_codon': x[first:first + 3],
                        'stop': codon,
                        'sequence': x[first:i + 3]
                    }

                first = None


# 7. Recherche Shine-Dalgarno
def find_sd(x, strand, pos, sd_min, sd_max):
    n = len(x)

    for motif in SD_MOTIFS:
        for dist in range(sd_min, sd_max + 1):

            end = pos - dist
            begin = end - len(motif)

            if begin >= 0 and x[begin:end] == motif:

                start, stop = coords(
                    begin + 1, end, n, strand
                )

                atg = coords(
                    pos + 1, pos + 3, n, strand
                )[0]

                return {
                    'strand': strand,
                    'position': start,
                    'end': stop,
                    'start_codon_position': atg,
                    'distance': dist,
                    'motif': motif
                }

    return None


# 8. Recherche des promoteurs -35 / -10
def find_promoters(
    x, strand, mismatch, gap_min, gap_max
):
    n = len(x)

    box10 = dict(
        hits(x, 'TATAAT', mismatch)
    )

    for i, d35 in hits(x, 'TTGACA', mismatch):

        for gap in range(gap_min, gap_max + 1):

            j = i + 6 + gap

            if j not in box10:
                continue

            d10 = box10[j]

            start, end = coords(
                i + 1, j + 6, n, strand
            )

            a = coords(
                i + 1, i + 6, n, strand
            )

            b = coords(
                j + 1, j + 6, n, strand
            )

            yield (d35 + d10, abs(gap - 17)), {
                'strand': strand,
                'start': start,
                'end': end,
                'box35': f'{a[0]}-{a[1]}',
                'box10': f'{b[0]}-{b[1]}',
                'spacing': gap,
                'mismatch_35': d35,
                'mismatch_10': d10
            }


# 9. Recherche des terminateurs rho-independants
def find_terminators(x, strand):
    n = len(x)

    for stem in range(
        TERM_DEFAULTS['stem_min'],
        TERM_DEFAULTS['stem_max'] + 1
    ):

        for loop in range(
            TERM_DEFAULTS['loop_min'],
            TERM_DEFAULTS['loop_max'] + 1
        ):

            size = 2 * stem + loop

            for i in range(n - size - 7):

                left = x[i:i + stem]

                gc = left.count('G') + left.count('C')

                if gc / stem < 0.5:
                    continue

                right = x[
                    i + stem + loop:i + size
                ]

                if rev(left) != right:
                    continue

                tail = x[
                    i + size:i + size + 8
                ]

                poly_t = 0

                for base in tail:
                    if base == 'T':
                        poly_t += 1
                    else:
                        break

                if poly_t < TERM_DEFAULTS['polyT_min']:
                    continue

                start, end = coords(
                    i + 1,
                    i + size + len(tail),
                    n,
                    strand
                )

                yield (
                    -(stem + gc),
                    -poly_t,
                    loop
                ), {
                    'strand': strand,
                    'start': start,
                    'end': end,
                    'stem': stem,
                    'loop': loop,
                    'polyT': poly_t
                }


# 10. Analyse complete
def analyze(raw, **params):

    p = {**DEFAULTS, **params}

    s = clean(raw)

    result = {
        'sequence': s,
        'error': None,
        'gc': 0,
        'orfs': [],
        'promoters': [],
        'terminators': [],
        'sd': []
    }

    invalid = sorted(set(s) - set('ATCG'))

    if not s:
        result['error'] = 'La sequence ADN est vide.'

    elif invalid:
        result['error'] = (
            f"Caracteres invalides : {', '.join(invalid)}"
        )

    if result['error']:
        return result

    min_aa = max(1, p['min_aa'])

    mismatch = min(2, max(0, p['mismatch']))

    prom_min = max(0, p['prom_min'])
    prom_max = max(prom_min, p['prom_max'])

    sd_min = max(0, p['sd_min'])
    sd_max = max(sd_min, p['sd_max'])

    starts = (
        {'ATG', 'GTG', 'TTG'}
        if p['alt_starts']
        else {'ATG'}
    )

    result['gc'] = round(
        100 * (
            s.count('G') + s.count('C')
        ) / len(s),
        2
    )

    promoters = []
    terminators = []

    # Analyse des deux brins
    for strand, x in (
        ('+', s),
        ('-', rev(s))
    ):

        # ORF et SD
        for pos, orf in find_orfs(
            x, strand, min_aa, starts
        ):

            result['orfs'].append(orf)

            site = find_sd(
                x, strand, pos, sd_min, sd_max
            )

            if site:
                result['sd'].append(site)

        # Promoteurs
        promoters += list(
            find_promoters(
                x,
                strand,
                mismatch,
                prom_min,
                prom_max
            )
        )

        # Terminateurs
        terminators += list(
            find_terminators(x, strand)
        )

    result['orfs'].sort(
        key=lambda o: o['aa'],
        reverse=True
    )

    result['promoters'] = best_only(promoters)

    result['terminators'] = best_only(terminators)

    return result


# 11. Recuperation des parametres du formulaire
def form_params():
    return {
        k: int(request.form.get(k, v))
        for k, v in DEFAULTS.items()
    }


# 12. Page principale
@app.route('/', methods=['GET', 'POST'])
def index():

    data = None
    params = dict(DEFAULTS)

    if request.method == 'POST':

        try:
            params = form_params()

            data = analyze(
                request.form.get('sequence', ''),
                **params
            )

        except ValueError:

            data = {
                'error': (
                    'Veuillez verifier les parametres numeriques.'
                )
            }

    return render_template(
        'index.html',
        data=data,
        params=params,
        example=EXAMPLE_SEQUENCE
    )


# 13. Exportation des resultats
@app.post('/export/<kind>')
def export(kind):

    if kind not in {
        'fasta',
        'orfs',
        'promoters',
        'terminators',
        'sd'
    }:

        return "Type d'export non autorise.", 400

    try:

        d = analyze(
            request.form.get('sequence', ''),
            **form_params()
        )

    except ValueError:

        return 'Parametres invalides.', 400

    if d['error']:
        return d['error'], 400

    if kind == 'fasta':

        return Response(
            f">BIAM_sequence\n{d['sequence']}\n",
            mimetype='text/plain',
            headers={
                'Content-Disposition':
                'attachment; filename=sequence_biam.fasta'
            }
        )

    rows = d[kind]

    out = io.StringIO()

    writer = csv.DictWriter(
        out,
        fieldnames=(
            list(rows[0])
            if rows
            else ['result']
        )
    )

    writer.writeheader()
    writer.writerows(rows)

    return Response(
        '\ufeff' + out.getvalue(),
        mimetype='text/csv',
        headers={
            'Content-Disposition':
            f'attachment; filename={kind}_biam.csv'
        }
    )


if __name__ == '__main__':
    app.run(debug=True)
