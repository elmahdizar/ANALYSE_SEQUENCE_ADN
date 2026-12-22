(function () {
  // ---------- Theme ----------
  const root = document.documentElement;
  const toggle = document.getElementById('themeToggle');
  const saved = localStorage.getItem('biam-theme') || 'light';
  root.setAttribute('data-theme', saved);

  function updateIcon() {
    const dark = root.getAttribute('data-theme') === 'dark';
    if (toggle && toggle.querySelector('.theme-icon')) {
      toggle.querySelector('.theme-icon').textContent = dark ? '☀️' : '🌙';
    }
  }
  updateIcon();

  if (toggle) {
    toggle.addEventListener('click', () => {
      const next = root.getAttribute('data-theme') === 'dark' ? 'light' : 'dark';
      root.setAttribute('data-theme', next);
      localStorage.setItem('biam-theme', next);
      updateIcon();
    });
  }

  // ---------- DOM refs ----------
  const textarea = document.getElementById('sequence');
  const fileInput = document.getElementById('fileInput');
  const browseBtn = document.getElementById('browseBtn');
  const dropzone = document.getElementById('dropzone');
  const seqLength = document.getElementById('seqLength');
  const seqName = document.getElementById('seqName');
  const copySeq = document.getElementById('copySeq');
  const loadExample = document.getElementById('loadExample');
  const clearSeq = document.getElementById('clearSeq');
  const form = document.getElementById('analysisForm');
  const submitBtn = document.getElementById('submitBtn');

  // ---------- Sequence helpers ----------
  function cleanSequence(raw) {
    return raw.toUpperCase().replace(/[^ATCG]/g, '');
  }

  function updateMeta() {
    if (!textarea || !seqLength) return;
    seqLength.textContent = cleanSequence(textarea.value || '').length + ' nt';
  }

  function readFile(file) {
    const reader = new FileReader();
    reader.onload = (e) => {
      const content = String(e.target.result || '');
      const firstLine = content.split(/\r?\n/)[0] || '';
      const name = firstLine.startsWith('>') ? firstLine.slice(1).trim() : file.name;
      textarea.value = content;
      if (seqName) seqName.textContent = 'Fichier : ' + name;
      updateMeta();
      renderViewerAndMap();
    };
    reader.readAsText(file);
  }

  // ---------- File upload ----------
  if (browseBtn && fileInput) {
    browseBtn.addEventListener('click', (e) => {
      e.preventDefault();
      fileInput.click();
    });
    fileInput.addEventListener('change', (e) => {
      if (e.target.files && e.target.files[0]) readFile(e.target.files[0]);
    });
  }

  if (dropzone) {
    ['dragenter', 'dragover'].forEach(evt =>
      dropzone.addEventListener(evt, (e) => { e.preventDefault(); dropzone.classList.add('dragover'); })
    );
    ['dragleave', 'drop'].forEach(evt =>
      dropzone.addEventListener(evt, (e) => { e.preventDefault(); dropzone.classList.remove('dragover'); })
    );
    dropzone.addEventListener('drop', (e) => {
      const file = e.dataTransfer.files[0];
      if (file) readFile(file);
    });
  }

  // ---------- Buttons ----------
  if (textarea) {
    textarea.addEventListener('input', () => {
      updateMeta();
      renderViewerAndMap();
    });
    updateMeta();
  }

  if (copySeq && textarea) {
    copySeq.addEventListener('click', async () => {
      try {
        await navigator.clipboard.writeText(textarea.value);
        copySeq.textContent = 'Copié ✓';
        setTimeout(() => (copySeq.textContent = 'Copier'), 1500);
      } catch (_) {}
    });
  }

  if (loadExample && textarea) {
    loadExample.addEventListener('click', () => {
      textarea.value = window.BIAM_EXAMPLE || '';
      if (seqName) seqName.textContent = 'Exemple : promoteur + ORF bactérien';
      updateMeta();
      renderViewerAndMap();
    });
  }

  if (clearSeq && textarea) {
    clearSeq.addEventListener('click', () => {
      textarea.value = '';
      if (seqName) seqName.textContent = '';
      updateMeta();
      renderViewerAndMap();
    });
  }

  if (form && submitBtn) {
    form.addEventListener('submit', () => {
      submitBtn.classList.add('loading');
      const label = submitBtn.querySelector('.btn-label');
      if (label) label.textContent = 'Analyse en cours…';
    });
  }

  // ---------- Table sorting ----------
  document.querySelectorAll('table.sortable th').forEach((th) => {
    th.addEventListener('click', () => {
      const table = th.closest('table');
      const tbody = table.querySelector('tbody');
      const index = Array.from(th.parentNode.children).indexOf(th);
      const asc = th.dataset.asc !== 'true';
      th.dataset.asc = asc;

      const rows = Array.from(tbody.querySelectorAll('tr'));
      rows.sort((a, b) => {
        const av = a.children[index].textContent.trim();
        const bv = b.children[index].textContent.trim();
        const an = parseFloat(av), bn = parseFloat(bv);
        if (!isNaN(an) && !isNaN(bn)) return asc ? an - bn : bn - an;
        return asc ? av.localeCompare(bv) : bv.localeCompare(av);
      });
      rows.forEach(r => tbody.appendChild(r));
    });
  });

  // ---------- Genome map + intelligent sequence viewer ----------
  const mapEl = document.getElementById('genomeMap');
  const viewerEl = document.getElementById('seqViewer');

  function renderAnnotatedSequence(seq, results) {
    if (!viewerEl) return;
    const n = seq.length;
    if (!n) { viewerEl.innerHTML = ''; return; }

    const marks = new Array(n).fill(null);

    function mark(start, end, cls) {
      for (let i = Math.max(0, start - 1); i < Math.min(n, end); i++) {
        if (!marks[i]) marks[i] = cls;
      }
    }

    (results.orfs || []).forEach(o => {
      mark(o.start, o.end, 'hl-orf');
      mark(o.start, o.start + 2, 'hl-start');
      mark(o.end - 2, o.end, 'hl-stop');
    });

    (results.promoters || []).forEach(p => {
      const [s35, e35] = String(p.box35).split('-').map(Number);
      const [s10, e10] = String(p.box10).split('-').map(Number);
      mark(s35, e35, 'hl-promoter');
      mark(s10, e10, 'hl-promoter');
    });

    (results.sd || []).forEach(s => {
      mark(s.position, s.position + 5, 'hl-sd');
    });

    (results.terminators || []).forEach(t => {
      mark(t.start, t.end, 'hl-terminator');
    });

    let html = '';
    let current = null;
    let buffer = '';

    for (let i = 0; i < n; i++) {
      const cls = marks[i];
      if (cls !== current) {
        if (buffer) {
          html += current ? `<span class="${current}">${buffer}</span>` : buffer;
        }
        buffer = '';
        current = cls;
      }
      buffer += seq[i];
    }
    if (buffer) {
      html += current ? `<span class="${current}">${buffer}</span>` : buffer;
    }
    viewerEl.innerHTML = html;
  }

  function renderGenomeMap(results, seqLen) {
    if (!mapEl) return;
    const n = seqLen || 1;
    const width = 1000;
    const height = 240;
    const pad = 55;
    const plotW = width - 2 * pad;
    const axisY = 115;
    const plusY = 80;
    const minusY = 150;
    const plusMarkY = 50;
    const minusMarkY = 195;

    let svg = `<svg viewBox="0 0 ${width} ${height}" xmlns="http://www.w3.org/2000/svg">`;

    svg += `<style>
      .gmap-axis { stroke: var(--ink); stroke-opacity: 0.35; }
      .gmap-tick { stroke: var(--ink); stroke-opacity: 0.3; }
      .gmap-label { fill: var(--muted); font-size: 10px; font-family: 'DM Sans', sans-serif; }
    </style>`;

    function dottedLine(x, y1, y2, color) {
      svg += `<line x1="${x}" y1="${y1}" x2="${x}" y2="${y2}" stroke="${color}" stroke-width="1" stroke-dasharray="3 3" opacity="0.5"/>`;
    }

    const step = Math.max(1, Math.round(n / 10));
    for (let bp = 0; bp <= n; bp += step) {
      const x = pad + (bp / n) * plotW;
      svg += `<line class="gmap-tick" x1="${x}" y1="${axisY}" x2="${x}" y2="${axisY + 7}" stroke-width="1"/>`;
      svg += `<text class="gmap-label" x="${x}" y="${axisY + 20}" text-anchor="middle">${bp}</text>`;
    }

    svg += `<line class="gmap-axis" x1="${pad}" y1="${axisY}" x2="${width - pad}" y2="${axisY}" stroke-width="2"/>`;

    svg += `<text class="gmap-label" x="${pad - 14}" y="${plusY + 5}" text-anchor="end" font-weight="700">+</text>`;
    svg += `<text class="gmap-label" x="${pad - 14}" y="${minusY + 5}" text-anchor="end" font-weight="700">−</text>`;

    (results.orfs || []).slice(0, 50).forEach(o => {
      const x1 = pad + (o.start / n) * plotW;
      const x2 = pad + (o.end / n) * plotW;
      const w = Math.max(8, x2 - x1);
      const y = o.strand === '+' ? plusY - 11 : minusY - 11;
      const arrowSize = 10;
      const arrowX = o.strand === '+' ? x1 + w : x1;
      const tip = o.strand === '+' ? x1 + w + arrowSize : x1 - arrowSize;

      svg += `<g class="gmap-item">`;
      svg += `<title>ORF ${o.start}–${o.end} pb · ${o.aa} aa · brin ${o.strand}</title>`;
      svg += `<rect x="${x1}" y="${y}" width="${w}" height="18" rx="4" fill="#10b981" fill-opacity="0.9" stroke="#065f46" stroke-width="1.2"/>`;
      svg += `<polygon points="${arrowX},${y} ${tip},${y + 9} ${arrowX},${y + 18}" fill="#10b981" stroke="#065f46" stroke-width="1"/>`;
      if (w > 55) {
        svg += `<text x="${x1 + w / 2}" y="${y + 13}" font-size="9" fill="#ffffff" font-weight="700" text-anchor="middle" pointer-events="none">${o.aa} aa</text>`;
      }
      svg += `</g>`;
    });

    (results.promoters || []).slice(0, 50).forEach(p => {
      const pos = parseInt(String(p.box35).split('-')[0], 10) || 1;
      const x = pad + (pos / n) * plotW;
      const y = p.strand === '+' ? plusMarkY : minusMarkY;
      dottedLine(x, y + 5, axisY - (p.strand === '+' ? 4 : -4), '#3b82f6');
      svg += `<g class="gmap-item">`;
      svg += `<circle cx="${x}" cy="${y}" r="5.5" fill="#3b82f6" stroke="#1e40af" stroke-width="1.2"/>`;
      svg += `<title>Promoteur ${p.box35} / ${p.box10} · espacement ${p.spacing} pb · brin ${p.strand}</title>`;
      svg += `</g>`;
    });

    (results.terminators || []).slice(0, 50).forEach(t => {
      const x = pad + (t.start / n) * plotW;
      const y = t.strand === '+' ? plusMarkY : minusMarkY;
      dottedLine(x, y + 5, axisY - (t.strand === '+' ? 4 : -4), '#f59e0b');
      svg += `<g class="gmap-item">`;
      svg += `<polygon points="${x},${y - 7} ${x + 7},${y + 6} ${x - 7},${y + 6}" fill="#f59e0b" stroke="#b45309" stroke-width="1.2"/>`;
      svg += `<title>Terminateur ${t.start}–${t.end} pb · tige ${t.stem} nt · boucle ${t.loop} nt · poly-T ${t.polyT}</title>`;
      svg += `</g>`;
    });

    (results.sd || []).slice(0, 50).forEach(s => {
      const x = pad + (s.position / n) * plotW;
      const y = s.strand === '+' ? plusMarkY : minusMarkY;
      dottedLine(x, y + 5, axisY - (s.strand === '+' ? 4 : -4), '#a855f7');
      svg += `<g class="gmap-item">`;
      svg += `<rect x="${x - 5}" y="${y - 5}" width="10" height="10" rx="2" fill="#a855f7" stroke="#6b21a8" stroke-width="1.2"/>`;
      svg += `<title>Site SD position ${s.position} · ATG à ${s.atg} · distance ${s.distance} pb · brin ${s.strand}</title>`;
      svg += `</g>`;
    });

    svg += `</svg>`;
    mapEl.innerHTML = svg;
  }

  function renderViewerAndMap() {
    if (!textarea) return;
    const seq = cleanSequence(textarea.value);
    let results = { orfs: [], promoters: [], terminators: [], sd: [] };
    if (mapEl && mapEl.dataset.results) {
      try { results = JSON.parse(mapEl.dataset.results); } catch (_) {}
    }
    renderAnnotatedSequence(seq, results);
    renderGenomeMap(results, seq.length);
  }

  renderViewerAndMap();

  // ---------- 3D DNA (Three.js) ----------
  function initDNA3D() {
    const container = document.getElementById('dna3d');
    if (!container || !window.THREE) return;

    const scene = new THREE.Scene();
    const camera = new THREE.PerspectiveCamera(45, container.clientWidth / container.clientHeight, 0.1, 100);
    camera.position.set(0, 0, 9);

    const renderer = new THREE.WebGLRenderer({ antialias: true, alpha: true });
    renderer.setSize(container.clientWidth, container.clientHeight);
    renderer.setPixelRatio(Math.min(window.devicePixelRatio, 2));
    container.appendChild(renderer.domElement);

    const group = new THREE.Group();
    scene.add(group);

    const turns = 2.2;
    const steps = 180;
    const radius = 1.4;
    const height = 5.2;
    const sphereGeo = new THREE.SphereGeometry(0.16, 12, 12);
    const matA = new THREE.MeshStandardMaterial({ color: 0x10b981, roughness: 0.4, metalness: 0.1 });
    const matB = new THREE.MeshStandardMaterial({ color: 0x0ea5e9, roughness: 0.4, metalness: 0.1 });

    for (let i = 0; i < steps; i++) {
      const t = i / steps;
      const angle = t * Math.PI * 2 * turns;
      const y = (t - 0.5) * height;
      const x1 = Math.cos(angle) * radius;
      const z1 = Math.sin(angle) * radius;
      const x2 = Math.cos(angle + Math.PI) * radius;
      const z2 = Math.sin(angle + Math.PI) * radius;

      const b1 = new THREE.Mesh(sphereGeo, matA);
      b1.position.set(x1, y, z1);
      group.add(b1);

      const b2 = new THREE.Mesh(sphereGeo, matB);
      b2.position.set(x2, y, z2);
      group.add(b2);
    }

    scene.add(new THREE.AmbientLight(0xffffff, 0.65));
    const light = new THREE.DirectionalLight(0xffffff, 0.9);
    light.position.set(5, 8, 6);
    scene.add(light);
    const light2 = new THREE.PointLight(0x2dd4bf, 1, 20);
    light2.position.set(-4, -3, 4);
    scene.add(light2);

    let dragging = false;
    let lastX = 0, lastY = 0;
    container.addEventListener('mousedown', (e) => { dragging = true; lastX = e.clientX; lastY = e.clientY; });
    window.addEventListener('mouseup', () => { dragging = false; });
    window.addEventListener('mousemove', (e) => {
      if (!dragging) return;
      const dx = e.clientX - lastX;
      const dy = e.clientY - lastY;
      group.rotation.y += dx * 0.01;
      group.rotation.x += dy * 0.005;
      lastX = e.clientX;
      lastY = e.clientY;
    });

    function resize() {
      const w = container.clientWidth;
      const h = container.clientHeight;
      renderer.setSize(w, h);
      camera.aspect = w / h;
      camera.updateProjectionMatrix();
    }
    window.addEventListener('resize', resize);

    function animate() {
      requestAnimationFrame(animate);
      if (!dragging) group.rotation.y += 0.004;
      renderer.render(scene, camera);
    }
    animate();
  }

  initDNA3D();
})();