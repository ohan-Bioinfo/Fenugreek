#!/usr/bin/env node
// Server-side render ECharts options (scripts/echarts/builders.js) to SVG, using the local ECharts 6.1.0 build.
// Usage: node scripts/echarts/render_ssr.js <data.json> <outdir>
const fs = require('fs'), path = require('path');
const echarts = require('/home/emz/Storage/Script/echarts/dist/echarts.js');
const B = require(path.join(__dirname, 'builders.js'));
const [dataFile, outDir] = process.argv.slice(2);
const d = JSON.parse(fs.readFileSync(dataFile, 'utf8'));
fs.mkdirSync(outDir, { recursive: true });
const jobs = [
  ['Fig5_dna_fingerprint', 1830, 1240, () => B.fingerprint(d)],
  ['echarts_pca', 900, 650, () => B.pca(d)],
  ['echarts_admixture', 1000, 520, () => B.admixture(d)],
  ['echarts_heritability', 950, 600, () => B.heritability(d)],
  ['echarts_correlation', 800, 700, () => B.correlation(d)],
  ['echarts_mantel', 800, 520, () => B.mantel(d)],
  ['echarts_performance', 800, 720, () => B.performance(d)],
  ['echarts_sequencing', 1100, 560, () => B.sequencing(d)],
];
for (const [name, w, h, f] of jobs) {
  const chart = echarts.init(null, null, { renderer: 'svg', ssr: true, width: w, height: h });
  chart.setOption(f());
  fs.writeFileSync(path.join(outDir, name + '.svg'), chart.renderToSVGString());
  chart.dispose();
  console.log('rendered', name);
}
