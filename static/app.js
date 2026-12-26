(function () {
  const $ = id => document.getElementById(id);
  const root = document.documentElement, toggle = $('themeToggle');
  function setTheme(t) {
    root.dataset.theme = t;
    localStorage.setItem('biam-theme', t);
    toggle.textContent = t === 'dark' ? 'Thème clair' : 'Thème sombre';
  }
  setTheme(localStorage.getItem('biam-theme') || 'light');
  toggle.onclick = () => setTheme(root.dataset.theme === 'dark' ? 'light' : 'dark');

  const area = $('sequence'), file = $('fileInput'), drop = $('dropzone');
  const clean = raw => raw.replace(/^\s*>.*$/gm, '').toUpperCase().replace(/[^ATCG]/g, '');
  function setSeq(value, name) {
    area.value = value;
    $('seqName').textContent = name || '';
    $('seqLength').textContent = clean(value).length + ' nt';
  }
  setSeq(area.value);
  area.oninput = () => $('seqLength').textContent = clean(area.value).length + ' nt';

  function readFile(f) {
    if (!f) return;
    const r = new FileReader();
    r.onload = () => setSeq(r.result, 'Fichier : ' + f.name);
    r.readAsText(f);
  }
  drop.onclick = () => file.click();
  file.onchange = () => readFile(file.files[0]);
  drop.ondragover = e => { e.preventDefault(); drop.classList.add('dragover'); };
  drop.ondragleave = () => drop.classList.remove('dragover');
  drop.ondrop = e => { e.preventDefault(); drop.classList.remove('dragover'); readFile(e.dataTransfer.files[0]); };
  $('loadExample').onclick = () => setSeq(window.BIAM_EXAMPLE, 'Exemple');
  $('clearSeq').onclick = () => setSeq('');
  $('copySeq').onclick = () => navigator.clipboard.writeText(area.value);
  $('analysisForm').onsubmit = () => { $('submitBtn').textContent = 'Analyse en cours…'; };

  document.querySelectorAll('th').forEach(th => th.onclick = () => {
    const body = th.closest('table').tBodies[0], i = th.cellIndex;
    const dir = th.dataset.dir = th.dataset.dir === '1' ? -1 : 1;
    [...body.rows].sort((a, b) => dir * a.cells[i].textContent.localeCompare(b.cells[i].textContent, 'fr', { numeric: true }))
      .forEach(row => body.appendChild(row));
  });

  const map = $('genomeMap');
  if (map) {
    const seq = map.dataset.sequence, n = seq.length || 1;
    const res = JSON.parse(map.dataset.results);
    const range = s => s.split('-').map(Number);

    // Séquence annotée : les signaux passent avant le fond ORF
    const marks = new Array(n).fill('');
    const mark = (a, b, c) => { for (let i = a - 1; i < Math.min(n, b); i++) if (!marks[i]) marks[i] = c; };
    res.promoters.forEach(p => { mark(...range(p.box35), 'hl-pro'); mark(...range(p.box10), 'hl-pro'); });
    res.sd.forEach(s => mark(s.position, s.position + 5, 'hl-sd'));
    res.terminators.forEach(t => mark(t.start, t.end, 'hl-ter'));
    res.orfs.forEach(o => {
      const plus = o.strand === '+';
      mark(o.start, o.start + 2, plus ? 'hl-start' : 'hl-stop');
      mark(o.end - 2, o.end, plus ? 'hl-stop' : 'hl-start');
    });
    res.orfs.forEach(o => mark(o.start, o.end, 'hl-orf'));
    let html = '';
    for (let i = 0, j = 0; i < n; i = j) {
      while (j < n && marks[j] === marks[i]) j++;
      html += `<span class="${marks[i]}">${seq.slice(i, j)}</span>`;
    }
    $('seqViewer').innerHTML = html;

    // Carte : un couloir par cadre de lecture
    const X = p => 40 + p / n * 950;
    const lanes = { '+3': 20, '+2': 52, '+1': 84, '-1': 176, '-2': 208, '-3': 240 };
    let svg = '<svg viewBox="0 0 1000 275">';
    for (const [f, y] of Object.entries(lanes))
      svg += `<rect x="40" y="${y}" width="950" height="26" rx="4" fill="var(--soft)"/><text x="6" y="${y + 18}" fill="var(--ink)">${f}</text>`;
    res.orfs.forEach(o => {   // triés du plus long au plus court
      const a = X(o.start), b = X(o.end), y = lanes[o.frame] + 3, h = Math.min(9, b - a);
      const plus = o.strand === '+';
      const pts = plus ? [[a, y], [b - h, y], [b, y + 10], [b - h, y + 20], [a, y + 20]]
                       : [[b, y], [a + h, y], [a, y + 10], [a + h, y + 20], [b, y + 20]];
      svg += `<polygon points="${pts.join(' ')}" fill="var(--${plus ? 'orf' : 'rev'})" stroke="var(--card)"><title>ORF ${o.start}–${o.end} · ${o.aa} aa · cadre ${o.frame}</title></polygon>`;
    });
    svg += '<line x1="40" x2="990" y1="143" y2="143" stroke="var(--ink)" stroke-width="2"/>';
    for (let k = 0; k <= 10; k++) {
      const p = Math.round(n * k / 10);
      svg += `<text x="${X(p)}" y="171" text-anchor="middle" font-size="10" fill="var(--ink)">${p}</text>`;
    }
    function sign(pos, strand, glyph, color, label) {
      svg += `<text x="${X(pos)}" y="${strand === '+' ? 132 : 157}" text-anchor="middle" fill="var(--${color})">${glyph}<title>${label}</title></text>`;
    }
    res.promoters.forEach(p => sign(range(p.box35)[0], p.strand, '●', 'pro', `Promoteur ${p.box35} / ${p.box10}`));
    res.terminators.forEach(t => sign(t.start, t.strand, '▲', 'ter', `Terminateur ${t.start}–${t.end}`));
    res.sd.forEach(s => sign(s.position, s.strand, '■', 'sd', `Site SD ${s.position}`));
    map.innerHTML = svg + '</svg>';
  }
})();
