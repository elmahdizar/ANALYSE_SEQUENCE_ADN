from flask import Flask, render_template, request, jsonify, Response
import csv, io

app = Flask(__name__)
STOP = {'TAA', 'TAG', 'TGA'}
COMP = str.maketrans('ATCG', 'TAGC')

EXAMPLE_SEQUENCE = (
    "TTGACATTTTTTTTTTTTTTTTTTTTTTTATAATAGGAGGTTTTATGAAAGCAATTTTAGGTGCGCTGATTCTGGCGCTGGCG"
    "GCCTGTGGCAATAAAAAAGCCGCTGAAGATGCGAAAGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGGCGG"
    "CGGCTTTTTTAAAAAACCCCCGGGGGGCCCCCTTTTTTT"
)


def clean(raw):
    return ''.join(c for c in raw.upper() if c in 'ATCG')


def rev(s):
    return s.translate(COMP)[::-1]


def hits(s, m, mm):
    return [
        {
            'start': i + 1,
            'end': i + len(m),
            'found': s[i:i + len(m)],
            'diff': sum(a != b for a, b in zip(s[i:i + len(m)], m)),
        }
        for i in range(max(0, len(s) - len(m) + 1))
        if sum(a != b for a, b in zip(s[i:i + len(m)], m)) <= mm
    ]


def analyze(raw, min_aa=10, mismatch=1, spacing_min=15, spacing_max=21):
    s = clean(raw)
    n = len(s)
    orfs, promoters, sd, terms = [], [], [], []

    for strand, x in [('+', s), ('-', rev(s))]:
        for frame in range(3):
            i = frame
            while i <= n - 3:
                if x[i:i + 3] == 'ATG':
                    j = i + 3
                    while j <= n - 3:
                        cod = x[j:j + 3]
                        if cod in STOP:
                            aa = (j + 3 - i) // 3 - 1
                            if aa >= min_aa:
                                a, b = i + 1, j + 3
                                if strand == '-':
                                    a, b = n - b + 1, n - a + 1
                                orfs.append({
                                    'strand': strand,
                                    'frame': f'{strand}{frame + 1}',
                                    'start': a,
                                    'end': b,
                                    'nt': j + 3 - i,
                                    'aa': aa,
                                    'stop': cod,
                                    'sequence': x[i:j + 3],
                                })
                            break
                        j += 3
                i += 3

        for a in hits(x, 'TTGACA', mismatch):
            for b in hits(x, 'TATAAT', mismatch):
                gap = b['start'] - a['end'] - 1
                if spacing_min <= gap <= spacing_max:
                    promoters.append({
                        'strand': strand,
                        'box35': f"{a['start']}-{a['end']}",
                        'box10': f"{b['start']}-{b['end']}",
                        'spacing': gap,
                    })

        for h in hits(x, 'AGGAGG', mismatch):
            for p in range(h['end'] + 7, min(n - 1, h['end'] + 9) + 1):
                if x[p - 1:p + 2] == 'ATG':
                    sd.append({
                        'strand': strand,
                        'position': h['start'],
                        'atg': p,
                        'distance': p - h['end'] - 1,
                    })

    for strand, x in [('+', s), ('-', rev(s))]:
        for stem in range(4, 9):
            for loop in range(3, 9):
                for i in range(max(0, n - 2 * stem - loop - 4)):
                    if x[i:i + stem].translate(COMP)[::-1] == x[i + stem + loop:i + 2 * stem + loop]:
                        k = i + 2 * stem + loop
                        while k < n and x[k] == 'T':
                            k += 1
                        if k - i >= 2 * stem + loop + 4:
                            terms.append({
                                'strand': strand,
                                'start': i + 1,
                                'end': k,
                                'stem': stem,
                                'loop': loop,
                                'polyT': k - i - 2 * stem - loop,
                            })

    return {
        'sequence': s,
        'invalid': sum(not c.isspace() and c.upper() not in 'ATCG' for c in raw),
        'gc': round(100 * (s.count('G') + s.count('C')) / n, 2) if n else 0,
        'orfs': sorted(orfs, key=lambda x: -x['aa']),
        'promoters': promoters,
        'terminators': terms,
        'sd': sd,
    }


@app.route('/', methods=['GET', 'POST'])
def index():
    data = None
    if request.method == 'POST':
        data = analyze(
            request.form.get('sequence', ''),
            int(request.form.get('min_aa', 10)),
            int(request.form.get('mismatch', 1)),
            int(request.form.get('spacing_min', 15)),
            int(request.form.get('spacing_max', 21)),
        )
    return render_template('index.html', data=data, example=EXAMPLE_SEQUENCE)


@app.post('/export/<kind>')
def export(kind):
    d = analyze(
        request.form.get('sequence', ''),
        int(request.form.get('min_aa', 10)),
        int(request.form.get('mismatch', 1)),
        int(request.form.get('spacing_min', 15)),
        int(request.form.get('spacing_max', 21)),
    )
    if kind == 'fasta':
        return Response(
            f">BIAM_sequence\n{d['sequence']}\n",
            mimetype='text/plain',
            headers={'Content-Disposition': 'attachment; filename=sequence_biam.fasta'},
        )
    rows = d.get(kind, [])
    out = io.StringIO()
    w = csv.DictWriter(out, fieldnames=list(rows[0]) if rows else ['result'])
    w.writeheader()
    w.writerows(rows)
    return Response(
        '\ufeff' + out.getvalue(),
        mimetype='text/csv',
        headers={'Content-Disposition': f'attachment; filename={kind}_biam.csv'},
    )


if __name__ == '__main__':
    app.run(debug=True)