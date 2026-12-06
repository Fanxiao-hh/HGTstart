#!/usr/bin/env node
/*
 * probe_download.js — does the "wide" (download) option render B/C labels fully?
 *
 * Renders Panel B and C with the SAME wide option the download button applies,
 * then checks that the full label strings are present in the SSR SVG. A label
 * that is clipped away would be missing or truncated here.
 *
 * usage: node probe_download.js <generated.html>
 */
'use strict';
const fs = require('fs');
const vm = require('vm');

const html = fs.readFileSync(process.argv[2], 'utf8');
const scripts = [];
const re = /<script>([\s\S]*?)<\/script>/g;
let m;
while ((m = re.exec(html)) !== null) scripts.push(m[1]);
const vendor = scripts.find(s => s.includes('registerLocale') && s.includes('version:"5'));
const custom = scripts.find(s => s.includes('const DATA'));
const DATA = JSON.parse(custom.match(/const DATA\s*=\s*(\{[\s\S]*?\})\s*;\s*\n/)[1]);

const exp = {};
const sb = { module: { exports: exp }, exports: exp, console, process,
             setTimeout, clearTimeout, setInterval, clearInterval };
sb.window = sb; sb.global = sb; sb.globalThis = sb; sb.self = sb;
vm.createContext(sb);
new vm.Script(vendor).runInContext(sb);
const echarts = [exp, sb.module.exports, sb.echarts].find(o => o && typeof o.init === 'function');

function allText(svg) {
  return (svg.match(/<text[^>]*>([\s\S]*?)<\/text>/g) || [])
    .map(t => t.replace(/<tspan[^>]*>/g, '').replace(/<\/tspan>/g, '')
               .replace(/<[^>]+>/g, '').trim()).join(' ');
}
function render(option, w, h) {
  const c = echarts.init(null, null, { renderer: 'svg', ssr: true, width: w, height: h });
  c.setOption(option);
  return allText(c.renderToSVGString());
}

// ---- Panel B (wide) ----
const b = DATA.panelB;
const total = b.donor_egt + b.donor_hgt + b.receptor_egt + b.receptor_hgt;
const pct = v => (100 * v / total).toFixed(2) + '%';
const rows = [
  { name: 'asDonor EGT', gene: b.donor_egt },
  { name: 'asReceptor EGT', gene: b.receptor_egt },
  { name: 'asDonor HGT', gene: b.donor_hgt },
  { name: 'asReceptor HGT', gene: b.receptor_hgt },
];
const bWide = render({
  series: [{ type: 'pie', radius: ['26%', '56%'], center: ['50%', '54%'],
    label: { show: true, overflow: 'none', alignTo: 'edge', edgeDistance: 16,
             formatter: p => p.data.name + '\n' + pct(p.data.gene), fontSize: 11, lineHeight: 15 },
    labelLine: { show: true, length: 12, length2: 16 },
    data: rows.map(r => ({ name: r.name, value: r.gene, gene: r.gene })) }],
}, 420, 420);

// ---- Panel C (wide) ----
const pc = DATA.panelC;
const sum = o => Object.values(o).reduce((a, x) => a + x, 0);
const nodes = Object.keys(pc).sort((a, x) => sum(pc[x]) - sum(pc[a])).slice(0, 15);
const kingdoms = ['Bacteria', 'Chromalveolata', 'Other_Euk', 'Metazoa', 'Fungi', 'Archaea', 'Viruses'];
const cWide = render({
  grid: { left: 220, right: 60, top: 20, bottom: 64 },
  xAxis: { type: 'value' },
  yAxis: { type: 'category', data: nodes, axisLabel: { fontSize: 11, overflow: 'none' } },
  series: kingdoms.map(k => ({ name: k, type: 'bar', stack: 't',
                               data: nodes.map(n => pc[n][k] || 0) })),
}, 700, 500);

console.log('=== Panel B (wide) ===');
let bOk = true;
for (const r of rows) {
  const name = r.name;
  const hit = bWide.includes(name);
  if (!hit) bOk = false;
  console.log('  %-16s %s', name, hit ? 'OK' : 'MISSING');
}
console.log('  percentages:', ['1.53%','31.48%','4.93%','62.06%'].map(p => p + (bWide.includes(p) ? '✓' : '✗')).join(' '));

console.log('=== Panel C (wide) ===');
let cOk = true;
for (const n of nodes.slice(0, 6)) {
  const hit = cWide.includes(n);
  if (!hit) cOk = false;
  console.log('  %-24s %s', n, hit ? 'OK' : 'MISSING');
}
console.log('  (top-15 y-axis labels all rendered:', nodes.every(n => cWide.includes(n)), ')');
if (!nodes.every(n => cWide.includes(n))) cOk = false;

console.log('\n' + (bOk && cOk ? 'PASS: download-mode labels render fully (B and C)'
                               : 'FAIL: some labels still missing'));
process.exit(bOk && cOk ? 0 : 1);
