/*
 * ECharts option builders for the fenugreek manuscript figures and the interactive dashboard.
 * Reference: Apache ECharts 6.1.0 local clone (/home/emz/Storage/Script/echarts) — heatmap, boxplot,
 * custom (error bars), scatter, bar; visualMap (piecewise + continuous); multi-grid layouts.
 * Used by: scripts/echarts/render_ssr.js (server-side SVG for the manuscript) and the HTML dashboard.
 * Neutral house colours (no Embryo branding): headings #24476B, accents #5B8C5A / #B5651D.
 */
(function (root) {
  const FONT = 'Liberation Sans, Arial, Helvetica, sans-serif';
  const INK = '#222222', MUTED = '#666666', GRIDLINE = '#E6E6E6';
  const REG = { 'Saudi-Central': '#1565C0', 'Saudi-South': '#EF6C00', 'Saudi-East': '#2E7D32', 'Foreign': '#C62828', 'Unknown': '#757575' };
  const LIN = { L1: '#24476B', L2: '#5B8C5A', admixed: '#B5651D' };
  const GENO = { '-1': '#D9D9D9', 0: '#2C5F8A', 1: '#F2B134', 2: '#C0504D' };
  const base = (o) => Object.assign({ animation: false, textStyle: { fontFamily: FONT, color: INK }, backgroundColor: '#FFFFFF' }, o);
  const ptitle = (txt, left, top, size) => ({ text: txt, left, top, textStyle: { fontSize: size || 17, fontWeight: 'bold', color: INK, fontFamily: FONT } });
  const legendBox = (items, left, top, size) => ({   // manual legend: coloured squares + text
    type: 'group', left, top,
    children: items.flatMap((it, i) => [
      { type: 'rect', shape: { x: 0, y: i * (size + 8), width: size, height: size }, style: { fill: it[1] } },
      { type: 'text', x: size + 6, y: i * (size + 8) + 1, style: { text: it[0], fill: INK, font: `${size}px ${FONT}` } }])
  });
  const quant = (a, q) => { const s = a.slice().sort((x, y) => x - y); const p = (s.length - 1) * q, b = Math.floor(p);
    return s[b] + (s[Math.min(b + 1, s.length - 1)] - s[b]) * (p - b); };

  // ---------------------------------------------------------------- fingerprint (manuscript figure)
  function fingerprint(d, W, H) {
    const n = d.labels.length, m = d.snps.length;
    const top = 70, rowH = 21, gH = rowH * n, annL = 205, annW = 38, gL = annL + annW + 8, gW = 860;
    const iL = gL + gW + 95, iW = gH;
    const bTop = top + gH + 265, bH = 290;
    const annData = [];
    d.order.forEach((a, i) => { annData.push([0, i, ['Saudi-Central', 'Saudi-South', 'Saudi-East', 'Foreign', 'Unknown'].indexOf(d.region[i])]);
                                annData.push([1, i, 10 + ['L1', 'admixed', 'L2'].indexOf(d.lineage[i])]); });
    const cls = Object.keys(d.pair_classes);
    const box = cls.map(k => { const v = d.pair_classes[k]; return [Math.min(...v), quant(v, .25), quant(v, .5), quant(v, .75), Math.max(...v)]; });
    const jit = []; cls.forEach((k, i) => d.pair_classes[k].forEach((v, j) => jit.push([i + ((j * 37) % 23 - 11) / 40, v])));
    const curve = d.curve, cn = curve.n_snps;
    const k3 = Object.keys(curve).find(k => k.startsWith('pairs_distinguished_ge') && !k.endsWith('ge1'));
    const npairs = n * (n - 1) / 2;
    const chrCol = (i) => (d.snp_chr[i] % 2 ? '#24476B' : '#B5651D');
    return base({
      title: [ptitle('A  Genotypes of the 43-SNP fingerprint panel', annL - 190, 20),
              ptitle('B  Pairwise genotype identity (3,474 SNPs)', iL - 10, 20),
              ptitle('C  Discrimination power of the panel', annL - 190, bTop - 60),
              ptitle('D  Pairwise identity by lineage class', iL - 10, bTop - 60)],
      grid: [{ left: annL, top, width: annW, height: gH }, { left: gL, top, width: gW, height: gH },
             { left: iL, top, width: iW, height: gH }, { left: gL - 40, top: bTop, width: gW + 40, height: bH },
             { left: iL + 40, top: bTop, width: iW - 40, height: bH }],
      xAxis: [
        { type: 'category', gridIndex: 0, data: ['Region', 'Lineage'], axisTick: { show: false }, axisLine: { show: false },
          axisLabel: { rotate: 90, fontSize: 12, color: MUTED, interval: 0 } },
        { type: 'category', gridIndex: 1, data: d.snps, axisTick: { show: false }, axisLine: { show: false },
          axisLabel: { rotate: 90, fontSize: 10, interval: 0, color: (v, i) => chrCol(i) },
          name: 'SNP (pseudochromosome : position, Mb)', nameLocation: 'middle', nameGap: 78, nameTextStyle: { fontSize: 14 } },
        { type: 'category', gridIndex: 2, data: d.labels, axisTick: { show: false }, axisLine: { show: false },
          axisLabel: { rotate: 90, fontSize: 11, interval: 0 } },
        { type: 'value', gridIndex: 3, min: 0, max: cn[cn.length - 1] + 1, name: 'number of panel SNPs (greedy order)',
          nameLocation: 'middle', nameGap: 32, nameTextStyle: { fontSize: 14 }, splitLine: { lineStyle: { color: GRIDLINE } }, axisLabel: { fontSize: 12 } },
        { type: 'category', gridIndex: 4, data: cls.map(k => `${k}\n(n = ${d.pair_classes[k].length})`), axisLabel: { fontSize: 12, interval: 0 } }],
      yAxis: [
        { type: 'category', gridIndex: 0, data: d.labels, inverse: true, axisTick: { show: false }, axisLine: { show: false },
          axisLabel: { fontSize: 12, interval: 0, color: (v, i) => REG[d.region[i]] } },
        { type: 'category', gridIndex: 1, data: d.labels, inverse: true, axisLabel: { show: false }, axisTick: { show: false }, axisLine: { show: false } },
        { type: 'category', gridIndex: 2, data: d.labels, inverse: true, axisLabel: { show: false }, axisTick: { show: false }, axisLine: { show: false } },
        { type: 'value', gridIndex: 3, min: 0, max: npairs, name: `accession pairs distinguished (of ${npairs})`, nameLocation: 'middle',
          nameGap: 52, nameTextStyle: { fontSize: 14 }, splitLine: { lineStyle: { color: GRIDLINE } }, axisLabel: { fontSize: 12 } },
        { type: 'value', gridIndex: 4, min: 0.45, max: 1, name: 'genotype identity', nameLocation: 'middle', nameGap: 46,
          nameTextStyle: { fontSize: 14 }, splitLine: { lineStyle: { color: GRIDLINE } }, axisLabel: { fontSize: 12 } }],
      visualMap: [
        { type: 'piecewise', seriesIndex: 0, show: false, pieces: [
          { value: 0, color: REG['Saudi-Central'] }, { value: 1, color: REG['Saudi-South'] }, { value: 2, color: REG['Saudi-East'] },
          { value: 3, color: REG.Foreign }, { value: 4, color: REG.Unknown },
          { value: 10, color: LIN.L1 }, { value: 11, color: LIN.admixed }, { value: 12, color: LIN.L2 }] },
        { type: 'piecewise', seriesIndex: 1, orient: 'horizontal', left: gL, top: top + gH + 115, itemWidth: 18, itemHeight: 14,
          textStyle: { fontSize: 13, fontFamily: FONT }, pieces: [
            { value: 0, label: 'homozygous major', color: GENO[0] }, { value: 1, label: 'heterozygous', color: GENO[1] },
            { value: 2, label: 'homozygous minor', color: GENO[2] }, { value: -1, label: 'missing', color: GENO[-1] }] },
        { type: 'continuous', seriesIndex: 2, min: 0.5, max: 1, calculable: false, orient: 'vertical', left: iL + iW + 18, top: top + 40,
          itemWidth: 16, itemHeight: 300, text: ['1.0', '0.5'], textStyle: { fontSize: 12, fontFamily: FONT },
          inRange: { color: ['#F7FBFF', '#C6DBEF', '#6BAED6', '#2171B5', '#08306B'] } }],
      series: [
        { type: 'heatmap', xAxisIndex: 0, yAxisIndex: 0, data: annData, itemStyle: { borderColor: '#fff', borderWidth: 1 } },
        { type: 'heatmap', xAxisIndex: 1, yAxisIndex: 1, data: d.geno, itemStyle: { borderColor: '#fff', borderWidth: 0.6 } },
        { type: 'heatmap', xAxisIndex: 2, yAxisIndex: 2, data: d.identity, itemStyle: { borderColor: '#fff', borderWidth: 0.4 } },
        { type: 'line', xAxisIndex: 3, yAxisIndex: 3, name: 'differ at ≥ 1 SNP', data: cn.map((x, i) => [x, curve.pairs_distinguished_ge1[i]]),
          symbol: 'circle', symbolSize: 6, lineStyle: { width: 2.5, color: '#24476B' }, itemStyle: { color: '#24476B' } },
        { type: 'line', xAxisIndex: 3, yAxisIndex: 3, name: 'differ at ≥ 3 SNPs', data: cn.map((x, i) => [x, curve[k3][i]]),
          symbol: 'diamond', symbolSize: 7, lineStyle: { width: 2.5, color: '#B5651D' }, itemStyle: { color: '#B5651D' },
          markLine: { silent: true, symbol: 'none', label: { fontSize: 12, color: '#555', textBorderWidth: 0, formatter: `all ${npairs} pairs` },
                      lineStyle: { type: 'dashed', color: MUTED }, data: [{ yAxis: npairs }] } },
        { type: 'boxplot', xAxisIndex: 4, yAxisIndex: 4, data: box, boxWidth: [20, 46],
          itemStyle: { color: '#EEF3F8', borderColor: '#24476B', borderWidth: 1.5 } },
        { type: 'scatter', xAxisIndex: 4, yAxisIndex: 4, data: jit, symbolSize: 4, itemStyle: { color: '#B5651D', opacity: 0.55 } }],
      legend: { data: ['differ at ≥ 1 SNP', 'differ at ≥ 3 SNPs'], left: gL + gW - 320, top: bTop + bH - 70, orient: 'vertical',
                textStyle: { fontSize: 13, fontFamily: FONT } },
      graphic: [legendBox([['Saudi-Central', REG['Saudi-Central']], ['Saudi-South', REG['Saudi-South']], ['Saudi-East', REG['Saudi-East']],
                           ['Foreign check', REG.Foreign], ['Unknown', REG.Unknown]], 12, top + gH + 80, 13),
                legendBox([['Lineage L1', LIN.L1], ['Admixed', LIN.admixed], ['Lineage L2', LIN.L2]], 160, top + gH + 80, 13)]
    });
  }

  // ---------------------------------------------------------------- dashboard charts
  function pca(d) {
    const sym = { L1: 'circle', L2: 'triangle', admixed: 'diamond' };
    const regions = Object.keys(REG).filter(r => d.pca.some(p => p.region === r));
    return base({
      title: ptitle('Genetic PCA (3,474 SNPs)', 'center', 8, 16), legend: { bottom: 0, data: regions },
      tooltip: { formatter: p => `${p.data.label}<br/>${p.data.region} · ${p.data.lineage}<br/>Q(L2) = ${p.data.q}` },
      grid: { left: 70, right: 30, top: 50, bottom: 70 },
      xAxis: { name: `PC1 (${d.pca_pct[0]} %)`, nameLocation: 'middle', nameGap: 28, splitLine: { lineStyle: { color: GRIDLINE } } },
      yAxis: { name: `PC2 (${d.pca_pct[1]} %)`, nameLocation: 'middle', nameGap: 45, splitLine: { lineStyle: { color: GRIDLINE } } },
      series: regions.map(r => ({ type: 'scatter', name: r, itemStyle: { color: REG[r], borderColor: '#fff' }, symbolSize: 13,
        data: d.pca.filter(p => p.region === r).map(p => ({ value: [p.pc1, p.pc2], symbol: sym[p.lineage], ...p })),
        label: { show: true, formatter: p => p.data.acc.replace('Fen', ''), position: 'right', fontSize: 11, color: '#333', textBorderWidth: 0 } }))
    });
  }
  function admixture(d) {
    const o = d.pca.slice().sort((a, b) => a.q - b.q || a.region.localeCompare(b.region));
    return base({
      title: ptitle('ADMIXTURE K = 2', 'center', 8, 16), legend: { bottom: 0 }, tooltip: { trigger: 'axis' },
      grid: { left: 60, right: 20, top: 50, bottom: 90 },
      xAxis: { type: 'category', data: o.map(p => p.label), axisLabel: { rotate: 90, fontSize: 10, color: (v, i) => REG[o[i].region] } },
      yAxis: { max: 1, name: 'ancestry', nameLocation: 'middle', nameGap: 38 },
      series: [{ type: 'bar', stack: 'q', name: 'L1', data: o.map(p => +(1 - p.q).toFixed(3)), itemStyle: { color: LIN.L1 }, barCategoryGap: '4%' },
               { type: 'bar', stack: 'q', name: 'L2', data: o.map(p => p.q), itemStyle: { color: LIN.L2 } }]
    });
  }
  function heritability(d) {
    const t = d.h2.slice().sort((a, b) => a.H2 - b.H2);
    return base({
      title: ptitle('Entry-mean heritability (95 % CI) and genetic advance', 'center', 8, 16), legend: { bottom: 0 },
      tooltip: { trigger: 'axis' }, grid: { left: 150, right: 40, top: 50, bottom: 60 },
      yAxis: { type: 'category', data: t.map(x => x.trait) },
      xAxis: [{ min: 0.5, max: 1, name: 'H²', position: 'bottom' }, { min: 0, max: 60, name: 'GAM (%)', position: 'top', splitLine: { show: false } }],
      series: [
        { type: 'bar', name: 'GAM (%)', xAxisIndex: 1, data: t.map(x => x.GAM), itemStyle: { color: '#D8E3EC' }, barWidth: '55%' },
        { type: 'custom', name: 'H² 95 % CI', xAxisIndex: 0, data: t.map((x, i) => [i, x.lo, x.hi]),
          renderItem: (p, api) => { const y = api.coord([api.value(1), api.value(0)]), y2 = api.coord([api.value(2), api.value(0)]);
            return { type: 'group', children: [{ type: 'line', shape: { x1: y[0], y1: y[1], x2: y2[0], y2: y2[1] }, style: { stroke: '#24476B', lineWidth: 2 } }] }; } },
        { type: 'scatter', name: 'H²', xAxisIndex: 0, data: t.map((x, i) => [x.H2, i]), symbolSize: 11, itemStyle: { color: '#B5651D' } }]
    });
  }
  function correlation(d) {
    const tr = d.corr_traits;
    return base({
      title: ptitle('Phenotypic correlations of genotype means (* BH < 0.05)', 'center', 8, 16),
      tooltip: { formatter: p => `${tr[p.data[1]]} × ${tr[p.data[0]]}: r = ${p.data[2]}` },
      grid: { left: 60, right: 90, top: 50, bottom: 50 },
      xAxis: { type: 'category', data: tr, splitArea: { show: false } }, yAxis: { type: 'category', data: tr, inverse: true },
      visualMap: { min: -1, max: 1, right: 10, top: 'middle', calculable: true, itemHeight: 220,
                   inRange: { color: ['#2166AC', '#92C5DE', '#F7F7F7', '#F4A582', '#B2182B'] } },
      series: [{ type: 'heatmap', data: d.corr.map(c => [c[0], c[1], c[2]]), itemStyle: { borderColor: '#fff', borderWidth: 1 },
                 label: { show: true, fontSize: 10, color: '#111', textBorderWidth: 0, formatter: p => (p.data[0] === p.data[1] ? '' : p.data[2].toFixed(2) + (d.corr.find(c => c[0] === p.data[0] && c[1] === p.data[1])[3] ? '*' : '')) } }]
    });
  }
  function mantel(d) {
    const lab = { combined_BLUP: 'Combined BLUP', means_2023: '2023', means_2024: '2024' };
    return base({
      title: ptitle('Genetic vs phenotypic distance', 'center', 8, 16), legend: { bottom: 0 }, tooltip: { trigger: 'axis' },
      grid: { left: 60, right: 20, top: 50, bottom: 60 }, xAxis: { type: 'category', data: d.mantel.map(m => lab[m.basis]) },
      yAxis: { min: 0, max: 0.8, name: 'r', nameLocation: 'middle', nameGap: 35 },
      series: [['pearson', 'Mantel (Pearson)', '#24476B'], ['spearman', 'Mantel (Spearman)', '#7FA7C9'], ['procrustes', 'Procrustes', '#5B8C5A']]
        .map(([k, n, c]) => ({ type: 'bar', name: n, data: d.mantel.map(m => +m[k].toFixed(2)), itemStyle: { color: c },
                              label: { show: true, position: 'top', fontSize: 10, color: '#333', textBorderWidth: 0 } }))
    });
  }
  function performance(d) {
    return base({
      title: ptitle('Performance index (6 traits) and seed yield', 'center', 8, 16), tooltip: { trigger: 'axis' },
      grid: { left: 130, right: 40, top: 50, bottom: 40 }, yAxis: { type: 'category', data: d.perf.map(p => p.acc) },
      xAxis: { name: 'index (mean z)', nameLocation: 'middle', nameGap: 25 },
      series: [{ type: 'bar', data: d.perf.map(p => ({ value: p.index, itemStyle: { color: REG[p.region] } })),
                 label: { show: true, position: 'right', fontSize: 9, color: '#333', textBorderWidth: 0, formatter: p => `${d.perf[p.dataIndex].yield} t/ha` } }]
    });
  }
  function sequencing(d) {
    const s = d.seq;
    return base({
      title: ptitle('Alignment to T. corniculata per accession', 'center', 8, 16), legend: { bottom: 0 }, tooltip: { trigger: 'axis' },
      grid: { left: 60, right: 60, top: 50, bottom: 70 }, xAxis: { type: 'category', data: s.Sample, axisLabel: { rotate: 90, fontSize: 10 } },
      yAxis: [{ max: 100, name: '%', nameLocation: 'middle', nameGap: 35 }, { name: 'Gb', position: 'right', splitLine: { show: false } }],
      series: [{ type: 'bar', name: 'mapped %', data: s['Mapped (%)'], itemStyle: { color: '#24476B' } },
               { type: 'bar', name: 'properly paired %', data: s['Properly paired (%)'], itemStyle: { color: '#5B8C5A' } },
               { type: 'bar', name: 'coverage ≥ 1× %', data: s['Coverage >=1x (%)'], itemStyle: { color: '#9BB7D4' } },
               { type: 'line', name: 'clean Gb', yAxisIndex: 1, data: s['Clean bases (Gb)'], itemStyle: { color: '#B5651D' } }]
    });
  }
  function identityOnly(d) {
    return base({
      title: ptitle('Pairwise genotype identity', 'center', 8, 16),
      tooltip: { formatter: p => `${d.labels[p.data[1]]} × ${d.labels[p.data[0]]}: ${p.data[2]}` },
      grid: { left: 130, right: 80, top: 50, bottom: 130 },
      xAxis: { type: 'category', data: d.labels, axisLabel: { rotate: 90, fontSize: 10 } },
      yAxis: { type: 'category', data: d.labels, inverse: true, axisLabel: { fontSize: 10, color: (v, i) => REG[d.region[i]] } },
      visualMap: { min: 0.5, max: 1, right: 5, top: 'middle', calculable: true, inRange: { color: ['#F7FBFF', '#C6DBEF', '#6BAED6', '#2171B5', '#08306B'] } },
      series: [{ type: 'heatmap', data: d.identity, itemStyle: { borderColor: '#fff', borderWidth: 0.5 } }]
    });
  }
  function genotypesOnly(d) {
    return base({
      title: ptitle('43-SNP fingerprint panel', 'center', 8, 16),
      tooltip: { formatter: p => `${d.labels[p.data[1]]} · ${d.snps[p.data[0]]}: ${['missing', 'hom major', 'het', 'hom minor'][p.data[2] + 1]}` },
      grid: { left: 130, right: 20, top: 50, bottom: 140 },
      xAxis: { type: 'category', data: d.snps, axisLabel: { rotate: 90, fontSize: 9 } },
      yAxis: { type: 'category', data: d.labels, inverse: true, axisLabel: { fontSize: 10, color: (v, i) => REG[d.region[i]] } },
      visualMap: { type: 'piecewise', orient: 'horizontal', bottom: 0, left: 'center', pieces: [
        { value: 0, label: 'hom major', color: GENO[0] }, { value: 1, label: 'het', color: GENO[1] },
        { value: 2, label: 'hom minor', color: GENO[2] }, { value: -1, label: 'missing', color: GENO[-1] }] },
      series: [{ type: 'heatmap', data: d.geno, itemStyle: { borderColor: '#fff', borderWidth: 0.5 } }]
    });
  }
  const api = { fingerprint, pca, admixture, heritability, correlation, mantel, performance, sequencing, identityOnly, genotypesOnly, REG, LIN };
  if (typeof module !== 'undefined' && module.exports) module.exports = api; else root.FenCharts = api;
})(typeof window !== 'undefined' ? window : this);
