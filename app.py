from flask import Flask, render_template, request, Response
import csv, io

app = Flask(__name__)
STOP = {'TAA', 'TAG', 'TGA'}
COMP = str.maketrans('ATCG', 'TAGC')
EXAMPLE_SEQUENCE = (
    "TTGACATTTTTTTTTTTTTTTTTTTTTTTATAATAGGAGGTTTTATGAAAGCAATTTTAGGTGCGCTGATTCTGGCGCTGGCG"
    "GCCTGTGGCAATAAAAAAGCCGCTGAAGATGCGAAAGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGG"
    "CGGCTTTTTTAAAAAACCCCCGGGGGGCCCCCTTTTTTT"
)


def body(raw):
    # Ignore les lignes d'en-tête FASTA (">...")
    return ''.join(l for l in raw.splitlines() if not l.lstrip().startswith('>'))


def clean(raw):
    return ''.join(c for c in body(raw).upper() if c in 'ATCG')


def rev(s):
    return s.translate(COMP)[::-1]


def hits(s, m, mm):
    out = []
    for i in range(len(s) - len(m) + 1):
        found = s[i:i + len(m)]
        if sum(a != b for a, b in zip(found, m)) <= mm:
            out.append((i + 1, i + len(m)))
    return out


AA = dict(zip((a + b + c for a in 'TCAG' for b in 'TCAG' for c in 'TCAG'),
              'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))


def best_orf(d):
    """ORF le plus long, avec les signaux situés autour (même brin)."""
    if not d['orfs']:
        return None
    o, n = d['orfs'][0], len(d['sequence'])
    plus = o['strand'] == '+'
    # p : position comptée dans le sens de lecture de l'ORF
    p = lambda x: x if plus else n - x + 1
    start = p(o['start'] if plus else o['end'])
    end = p(o['end'] if plus else o['start'])
    atg = o['start'] if plus else o['end'] - 2
    same = lambda key: [x for x in d[key] if x['strand'] == o['strand']]
    sd = [x for x in same('sd') if x['atg'] == atg]
    pro = [x for x in same('promoters')
           if 0 < start - max(map(p, map(int, x['box10'].split('-')))) <= 200]
    ter = [x for x in same('terminators')
           if 0 <= min(p(x['start']), p(x['end'])) - end <= 150]
    return {**o,
            'protein': ''.join(AA[o['sequence'][i:i + 3]] for i in range(0, o['nt'] - 3, 3)),
            'sd_site': sd[0] if sd else None,
            'promoter': pro[0] if pro else None,
            'terminator': max(ter, key=lambda t: t['stem']) if ter else None}


def analyze(raw, min_aa=30, mismatch=1, spacing_min=15, spacing_max=19,
            sd_min=4, sd_max=13):
    s = clean(raw)
    n = len(s)
    orfs, promoters, sd, terms = [], [], [], []

    for strand, x in [('+', s), ('-', rev(s))]:
        # Positions toujours exprimées sur le brin +
        def pos(a, b):
            return (a, b) if strand == '+' else (n - b + 1, n - a + 1)

        for frame in range(3):
            for i in range(frame, n - 2, 3):
                if x[i:i + 3] != 'ATG':
                    continue
                for j in range(i + 3, n - 2, 3):
                    cod = x[j:j + 3]
                    if cod in STOP:
                        aa = (j - i) // 3
                        if aa >= min_aa:
                            a, b = pos(i + 1, j + 3)
                            orfs.append({'strand': strand, 'frame': f'{strand}{frame + 1}',
                                         'start': a, 'end': b, 'nt': j + 3 - i, 'aa': aa,
                                         'stop': cod, 'sequence': x[i:j + 3]})
                        break

        boxes10 = hits(x, 'TATAAT', mismatch)
        for a35, b35 in hits(x, 'TTGACA', mismatch):
            for a10, b10 in boxes10:
                gap = a10 - b35 - 1
                if spacing_min <= gap <= spacing_max:
                    promoters.append({'strand': strand,
                                      'box35': '%d-%d' % pos(a35, b35),
                                      'box10': '%d-%d' % pos(a10, b10),
                                      'spacing': gap})

        for a, b in hits(x, 'AGGAGG', mismatch):
            for p in range(b + sd_min + 1, min(n - 2, b + sd_max + 1) + 1):
                if x[p - 1:p + 2] == 'ATG':
                    sd.append({'strand': strand, 'position': pos(a, b)[0],
                               'atg': pos(p, p + 2)[0], 'distance': p - b - 1})

        for stem in range(4, 9):
            for loop in range(3, 9):
                for i in range(max(0, n - 2 * stem - loop - 4)):
                    if rev(x[i:i + stem]) == x[i + stem + loop:i + 2 * stem + loop]:
                        k = i + 2 * stem + loop
                        while k < n and x[k] == 'T':
                            k += 1
                        tail = k - i - 2 * stem - loop
                        if tail >= 4:
                            a, b = pos(i + 1, k)
                            terms.append({'strand': strand, 'start': a, 'end': b,
                                          'stem': stem, 'loop': loop, 'polyT': tail})

    return {
        'sequence': s,
        'invalid': sum(not c.isspace() and c.upper() not in 'ATCG' for c in body(raw)),
        'gc': round(100 * (s.count('G') + s.count('C')) / n, 2) if n else 0,
        'orfs': sorted(orfs, key=lambda o: -o['aa']),
        'promoters': promoters,
        'terminators': terms,
        'sd': sd,
    }


def run_from_form():
    f = request.form
    return analyze(f.get('sequence', ''), int(f.get('min_aa', 30)), int(f.get('mismatch', 1)),
                   int(f.get('spacing_min', 15)), int(f.get('spacing_max', 19)),
                   int(f.get('sd_min', 4)), int(f.get('sd_max', 13)))


@app.route('/', methods=['GET', 'POST'])
def index():
    data = run_from_form() if request.method == 'POST' else None
    return render_template('index.html', data=data, best=best_orf(data) if data else None, example=EXAMPLE_SEQUENCE)


@app.post('/export/<kind>')
def export(kind):
    d = run_from_form()
    if kind == 'fasta':
        return Response(f">BIAM_sequence\n{d['sequence']}\n", mimetype='text/plain',
                        headers={'Content-Disposition': 'attachment; filename=sequence_biam.fasta'})
    if kind not in ('orfs', 'promoters', 'terminators', 'sd'):
        return Response('Export inconnu', status=404)
    rows = d[kind]
    out = io.StringIO()
    w = csv.DictWriter(out, fieldnames=list(rows[0]) if rows else ['result'])
    w.writeheader()
    w.writerows(rows)
    return Response('\ufeff' + out.getvalue(), mimetype='text/csv',
                    headers={'Content-Disposition': f'attachment; filename={kind}_biam.csv'})


if __name__ == '__main__':
    app.run(debug=True)