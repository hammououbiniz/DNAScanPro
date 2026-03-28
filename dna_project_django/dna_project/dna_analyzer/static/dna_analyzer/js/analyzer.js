/* ============================================================
   ADN Analyzer — Frontend JS
   Communicates with Django API and renders all results.
   ============================================================ */

const AA_TYPE = {
  'A':'hydro','V':'hydro','L':'hydro','I':'hydro','P':'hydro',
  'F':'hydro','W':'hydro','M':'hydro','G':'hydro',
  'S':'polar','T':'polar','C':'polar','Y':'polar','N':'polar','Q':'polar',
  'D':'charge','E':'charge','K':'charge','R':'charge','H':'charge',
  '*':'stop'
};

const FRAME_CLS = ['f1','f2','f3','fr1','fr2','fr3'];

// ──────────────────────────────────────────────
// UI helpers
// ──────────────────────────────────────────────
function showTab(id) {
  document.querySelectorAll('.panel').forEach(p => p.classList.remove('active'));
  document.querySelectorAll('.tab').forEach(t => t.classList.remove('active'));
  document.getElementById(id).classList.add('active');
  const order = ['tab-orf','tab-coding','tab-promoteur','tab-term','tab-sd'];
  const idx = order.indexOf(id);
  if (idx >= 0) document.querySelectorAll('.tab')[idx].classList.add('active');
}

function loadExample() {
  document.getElementById('seqInput').value = EXAMPLE_SEQ;
}

function clearAll() {
  document.getElementById('seqInput').value = '';
  document.getElementById('results').style.display = 'none';
  document.getElementById('error-box').style.display = 'none';
}

function setLoading(on) {
  document.getElementById('loading').style.display = on ? 'flex' : 'none';
  document.querySelector('.btn-primary').disabled = on;
}

function showError(msg) {
  const box = document.getElementById('error-box');
  box.textContent = '⚠ ' + msg;
  box.style.display = 'block';
}

function hideError() {
  document.getElementById('error-box').style.display = 'none';
}

// ──────────────────────────────────────────────
// Main entry point
// ──────────────────────────────────────────────
async function runAnalysis() {
  hideError();
  const seq = document.getElementById('seqInput').value.trim();
  if (!seq) { showError('Veuillez entrer une séquence ADN.'); return; }

  setLoading(true);
  try {
    const resp = await fetch('/api/analyze/', {
      method: 'POST',
      headers: {
        'Content-Type': 'application/json',
        'X-CSRFToken': CSRF_TOKEN,
      },
      body: JSON.stringify({ sequence: seq }),
    });

    const data = await resp.json();
    if (!resp.ok || data.error) {
      showError(data.error || 'Erreur serveur.');
      setLoading(false);
      return;
    }

    renderAll(data);
    document.getElementById('results').style.display = 'block';
    document.getElementById('results').scrollIntoView({ behavior: 'smooth' });
  } catch (e) {
    showError('Erreur de connexion au serveur : ' + e.message);
  } finally {
    setLoading(false);
  }
}

// ──────────────────────────────────────────────
// Render all tabs
// ──────────────────────────────────────────────
function renderAll(data) {
  renderGlobalStats(data.stats);
  renderORFTab(data);
  renderCodingTab(data);
  renderPromoterTab(data);
  renderTermTab(data);
  renderSDTab(data);
  showTab('tab-orf');
}

// ── Global stats bar ──────────────────────────
function renderGlobalStats(s) {
  document.getElementById('global-stats').innerHTML = `
    <div class="stat-box">
      <div class="stat-val" style="color:var(--accent)">${s.seq_length}</div>
      <div class="stat-lbl">Longueur (nt)</div>
    </div>
    <div class="stat-box">
      <div class="stat-val" style="color:#339af0">${s.gc_content}%</div>
      <div class="stat-lbl">%GC</div>
    </div>
    <div class="stat-box">
      <div class="stat-val" style="color:var(--accent3)">${s.orf_count}</div>
      <div class="stat-lbl">ORFs totaux</div>
    </div>
    <div class="stat-box">
      <div class="stat-val" style="color:var(--accent4)">${s.longest_orf}</div>
      <div class="stat-lbl">Plus long ORF (nt)</div>
    </div>
    <div class="stat-box">
      <div class="stat-val" style="color:var(--accent2)">${s.promoter_count}</div>
      <div class="stat-lbl">Promoteurs</div>
    </div>
    <div class="stat-box">
      <div class="stat-val" style="color:#51cf66">${s.sd_count}</div>
      <div class="stat-lbl">Sites SD</div>
    </div>
  `;
}

// ── Tab 1: ORFs ───────────────────────────────
function renderORFTab(data) {
  const { all_orfs, sequence, stats } = data;

  // Table
  const tbody = document.getElementById('orf-tbody');
  if (!all_orfs || all_orfs.length === 0) {
    tbody.innerHTML = '<tr><td colspan="8" class="empty">Aucun ORF détecté.</td></tr>';
  } else {
    tbody.innerHTML = all_orfs.map((o, idx) => {
      const fi = o.strand === '+' ? o.frame - 1 : o.frame + 2;
      const barW = Math.min(100, o.score_pct);
      const isBest = idx === 0 ? ' class="best-orf"' : '';
      const star = idx === 0 ? '⭐ ' : '';
      const strandColor = o.strand === '+' ? 'var(--accent)' : 'var(--accent2)';
      const strandLabel = o.strand === '+' ? "5'→3' (+)" : "3'→5' (−)";
      return `<tr${isBest}>
        <td><span class="frame-badge ${FRAME_CLS[fi] || 'f1'}">F${o.frame}</span>${star}Cadre ${o.frame}</td>
        <td style="color:${strandColor}">${strandLabel}</td>
        <td>${o.orig_start_display}</td>
        <td>${o.orig_end_display}</td>
        <td>${o.length}</td>
        <td>${o.aa_length}</td>
        <td>${o.mw_kda} kDa</td>
        <td>
          <div style="background:var(--accent);height:4px;width:${barW}%;border-radius:2px;display:inline-block;vertical-align:middle;margin-right:6px"></div>
          ${o.score_pct}%
        </td>
      </tr>`;
    }).join('');
  }

  // Sequence visualization with ORF highlighting
  const seqViz = document.getElementById('seq-viz');
  const plusOrfs = (all_orfs || []).filter(o => o.strand === '+').slice(0, 5);
  seqViz.innerHTML = colorizeSequence(sequence, plusOrfs);
}

function colorizeSequence(seq, orfList) {
  const map = new Array(seq.length).fill(null);
  orfList.forEach(orf => {
    for (let i = orf.start; i < orf.end; i++) if (!map[i]) map[i] = 'orf';
    map[orf.start] = 'start';
    map[orf.start + 1] = 'start';
    map[orf.start + 2] = 'start';
    map[orf.end - 3] = 'stop';
    map[orf.end - 2] = 'stop';
    map[orf.end - 1] = 'stop';
  });

  let html = '';
  for (let i = 0; i < seq.length; i++) {
    const b = seq[i];
    const t = map[i];
    const ntCls = 'nt-' + b;
    let extra = '';
    if (t === 'start') extra = ' hl-start';
    else if (t === 'stop') extra = ' hl-stop';
    else if (t === 'orf') extra = ' hl-orf';
    html += `<span class="${ntCls}${extra}">${b}</span>`;
  }
  return html;
}

// ── Tab 2: Coding ORF ─────────────────────────
function renderCodingTab(data) {
  const { best_orf, all_orfs } = data;

  if (!best_orf) {
    document.getElementById('best-orf-info').innerHTML = '<div class="empty">Aucun ORF trouvé.</div>';
    document.getElementById('protein-seq').innerHTML = '';
    return;
  }

  const strandLabel = best_orf.strand === '+' ? "sens 5'→3'" : "antisens 3'→5'";

  document.getElementById('best-orf-info').innerHTML = `
    <div class="stats-grid" style="margin-bottom:16px;">
      <div class="stat-box"><div class="stat-val" style="color:var(--accent)">${best_orf.length}</div><div class="stat-lbl">Longueur (nt)</div></div>
      <div class="stat-box"><div class="stat-val" style="color:var(--accent3)">${best_orf.aa_length}</div><div class="stat-lbl">Acides aminés</div></div>
      <div class="stat-box"><div class="stat-val" style="color:var(--accent4)">${best_orf.orig_start_display}</div><div class="stat-lbl">Position Start</div></div>
      <div class="stat-box"><div class="stat-val" style="color:var(--accent2)">${best_orf.orig_end_display}</div><div class="stat-lbl">Position Stop</div></div>
      <div class="stat-box"><div class="stat-val" style="color:#339af0">${best_orf.strand}</div><div class="stat-lbl">Brin</div></div>
      <div class="stat-box"><div class="stat-val" style="color:#51cf66">~${best_orf.mw_kda} kDa</div><div class="stat-lbl">Masse mol. approx.</div></div>
    </div>
    <div class="info-box">
      <strong>Critères de sélection de l'ORF codant :</strong><br>
      ✔ Séquence la plus longue (${best_orf.length} nt) parmi ${all_orfs.length} ORF(s) détectés<br>
      ✔ Débute par le codon d'initiation <strong>ATG</strong><br>
      ✔ Se termine par un codon stop (<strong>TAA / TAG / TGA</strong>)<br>
      ✔ Brin : ${strandLabel} | Cadre de lecture : +${best_orf.frame}
    </div>
  `;

  // Color-coded protein
  const protein = best_orf.protein || '';
  const protHtml = protein.split('').map(aa => {
    const t = AA_TYPE[aa] || 'polar';
    const cls = { hydro:'aa-hydro', polar:'aa-polar', charge:'aa-charge', stop:'aa-stop' }[t];
    return `<span class="${cls}" title="${aa}">${aa}</span>`;
  }).join('');
  document.getElementById('protein-seq').innerHTML = protHtml || '<span style="color:var(--muted)">—</span>';
}

// ── Tab 3.1: Promoteurs ───────────────────────
function renderPromoterTab(data) {
  const { promoters, box10_hits, box35_hits } = data;
  let html = '';

  if (promoters && promoters.length > 0) {
    html += `<p style="color:var(--muted);font-size:12px;margin-bottom:16px;">
      <span style="color:var(--accent);font-weight:700">${promoters.length}</span> région(s) promotrice(s) complète(s) détectée(s)
    </p>`;
    promoters.forEach((p, i) => {
      const optBadge = p.is_optimal
        ? '<span style="color:var(--accent);font-size:10px">✔ OPTIMAL</span>'
        : '<span style="color:var(--accent4);font-size:10px">△ ACCEPTABLE</span>';
      html += `<div class="motif-row">
        <div class="motif-pos">#${i + 1}</div>
        <div style="flex:1">
          <div style="display:flex;gap:12px;flex-wrap:wrap;align-items:center;margin-bottom:8px;">
            <span style="color:var(--accent4);font-size:10px;letter-spacing:2px;">BOX −35</span>
            <span class="motif-seq" style="color:var(--accent4)">${p.box35.seq}</span>
            <span class="motif-info">pos. ${p.box35.pos_display} | ${p.box35.mismatches} mismatch(es)</span>
          </div>
          <div style="display:flex;gap:12px;flex-wrap:wrap;align-items:center;margin-bottom:8px;">
            <span style="color:var(--accent3);font-size:10px;letter-spacing:2px;">BOX −10</span>
            <span class="motif-seq" style="color:var(--accent3)">${p.box10.seq}</span>
            <span class="motif-info">pos. ${p.box10.pos_display} | ${p.box10.mismatches} mismatch(es)</span>
          </div>
          <div style="color:var(--muted);font-size:11px;">
            Espacement : <span style="color:var(--accent)">${p.spacing} pb</span> — ${optBadge}
          </div>
        </div>
      </div>`;
    });
  } else {
    html = `<div class="empty">
      Aucune paire −35/−10 avec espacement optimal (15-19 pb) trouvée.<br>
      <span style="font-size:11px">Box −10 isolées : ${box10_hits ? box10_hits.length : 0} | Box −35 isolées : ${box35_hits ? box35_hits.length : 0}</span>
    </div>`;
  }

  // Isolated hits
  const hasIsolated = (box35_hits && box35_hits.length) || (box10_hits && box10_hits.length);
  if (hasIsolated) {
    html += `<div style="margin-top:20px;padding-top:16px;border-top:1px solid var(--border)">
      <div style="color:var(--muted);font-size:10px;letter-spacing:2px;margin-bottom:12px;">SITES ISOLÉS (sans paire complète)</div>`;
    (box35_hits || []).slice(0, 8).forEach(h => {
      html += `<div class="motif-row">
        <div class="motif-pos" style="color:var(--accent4)">−35</div>
        <span class="motif-seq" style="color:var(--accent4)">${h.seq}</span>
        <span class="motif-info">pos. ${h.pos_display} | ${h.mismatches} mis.</span>
      </div>`;
    });
    (box10_hits || []).slice(0, 8).forEach(h => {
      html += `<div class="motif-row">
        <div class="motif-pos" style="color:var(--accent3)">−10</div>
        <span class="motif-seq" style="color:var(--accent3)">${h.seq}</span>
        <span class="motif-info">pos. ${h.pos_display} | ${h.mismatches} mis.</span>
      </div>`;
    });
    html += '</div>';
  }

  document.getElementById('promoter-results').innerHTML = html;
}

// ── Tab 3.2: Terminateurs ─────────────────────
function renderTermTab(data) {
  const { terminators } = data;
  let html = '';

  if (!terminators || terminators.length === 0) {
    html = '<div class="empty">Aucun terminateur Rho-indépendant détecté.</div>';
  } else {
    html += `<p style="color:var(--muted);font-size:12px;margin-bottom:16px;">
      <span style="color:var(--accent);font-weight:700">${terminators.length}</span> terminateur(s) potentiel(s) trouvé(s)
    </p>`;
    terminators.slice(0, 10).forEach((t, i) => {
      html += `<div class="motif-row">
        <div class="motif-pos">#${i + 1}</div>
        <div style="flex:1">
          <div style="font-family:'Space Mono';font-size:12px;letter-spacing:1px;margin-bottom:6px;">
            <span style="color:#339af0" title="Tige 1 (5')">${t.stem1}</span>
            <span style="color:var(--muted)" title="Boucle">[${t.loop}]</span>
            <span style="color:#339af0" title="Tige 2 (complémentaire)">${t.stem2}</span>
            <span style="color:var(--accent4)" title="Queue polyT">${t.poly_t}</span>
          </div>
          <div style="color:var(--muted);font-size:11px;">
            pos. ${t.pos_display}–${t.end}
            | Tige : <span style="color:var(--accent)">${t.stem_len} pb</span>
            | Boucle : ${t.loop_len} nt
            | Mis. : ${t.mismatches}
            | polyT : <span style="color:var(--accent4)">${t.poly_t.length} T</span>
            | Score : ${t.score}
          </div>
        </div>
      </div>`;
    });
  }

  document.getElementById('term-results').innerHTML = html;
}

// ── Tab 3.3: Shine-Dalgarno ───────────────────
function renderSDTab(data) {
  const { sd_hits } = data;
  let html = '';

  if (!sd_hits || sd_hits.length === 0) {
    html = '<div class="empty">Aucune séquence Shine-Dalgarno trouvée en amont des codons ATG.</div>';
  } else {
    html += `<p style="color:var(--muted);font-size:12px;margin-bottom:16px;">
      <span style="color:var(--accent);font-weight:700">${sd_hits.length}</span> site(s) SD potentiel(s) détecté(s)
    </p>`;
    sd_hits.slice(0, 20).forEach((s, i) => {
      const consensusBadge = s.is_consensus
        ? '<span style="color:var(--accent);font-size:10px">✔ Consensus parfait</span>'
        : '';
      html += `<div class="motif-row">
        <div class="motif-pos">#${i + 1}</div>
        <span class="motif-seq" style="color:var(--accent2)">${s.seq}</span>
        <div style="flex:1">
          <div style="font-size:11px;color:var(--muted);">
            pos. SD : <span style="color:var(--text)">${s.pos_display}</span>
            | ATG pos. : <span style="color:var(--accent)">${s.atg_pos_display}</span>
            | Distance : <span style="color:var(--accent)">${s.distance} nt</span>
            | Mismatch(es) : ${s.mismatches}
            ${consensusBadge}
          </div>
        </div>
      </div>`;
    });
  }

  document.getElementById('sd-results').innerHTML = html;
}
