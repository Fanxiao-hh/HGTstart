#!/usr/bin/env node
/*
 * probe_cartesian.js — does this ECharts build really render a `graph` series
 * inside a cartesian2d coordinate system (tree + Ga yAxis in one panel)?
 *
 * Loads the vendor bundle embedded in the generated HTML, feeds it the REAL
 * panelA data with the same option shape the page uses, renders through SSR and
 * counts the resulting SVG elements. Zero paths would mean the panel is blank.
 *
 * usage: node probe_cartesian.js <generated.html>
 */
'use strict';
const fs = require('fs');
const vm = require('vm');

const file = process.argv[2];
const html = fs.readFileSync(file, 'utf8');

const scripts = [];
const re = /<script>([\s\S]*?)<\/script>/g;
let m;
while ((m = re.exec(html)) !== null) scripts.push(m[1]);
const vendor = scripts.find(s => s.includes('registerLocale') && s.includes('version:"5'));
if (!vendor) { console.error('vendor echarts not found'); process.exit(1); }

const custom = scripts.find(s => s.includes('const DATA'));
const dataJson = custom.match(/const DATA\s*=\s*(\{[\s\S]*?\})\s*;\s*\n/)[1];
const DATA = JSON.parse(dataJson);

const exp = {};
const sandbox = { module: { exports: exp }, exports: exp, console, process,
                  setTimeout, clearTimeout, setInterval, clearInterval };
sandbox.window = sandbox;
sandbox.global = sandbox;
sandbox.globalThis = sandbox;
sandbox.self = sandbox;
vm.createContext(sandbox);
new vm.Script(vendor, { filename: 'embedded-echarts.js' }).runInContext(sandbox);
const echarts = [exp, sandbox.module.exports, sandbox.echarts]
  .find(o => o && typeof o.init === 'function');
if (!echarts || !echarts.init) { console.error('echarts not exported'); process.exit(1); }
console.log('echarts version:', echarts.version);

const A = DATA.panelA;
const LAY = DATA.layout;
const ticks = DATA.time_ticks;
const yBottom = ticks[0].py;
const stepPx = ticks[0].py - ticks[1].py;
const yTop = ticks[ticks.length - 1].py;
const gaOfPy = py => (yBottom - py) / stepPx * 0.5;

const nodes = A.tree_nodes.map(t => ({
  name: t.name, value: [t.px, t.py],
  symbolSize: t.invisible ? 0 : (t.is_donor ? 26 : 6),
  itemStyle: { color: t.invisible ? 'transparent' : '#2b8cbe' },
  label: { show: !t.invisible && (t.is_donor || t.is_phylum), formatter: t.display || t.sn, fontSize: 12 },
}));
const treeEdges = A.tree_links.map(l => ({ source: l[0], target: l[1],
  lineStyle: { color: '#666', width: 1, opacity: 0.7, curveness: 0 } }));
const chordEdges = A.chord_links.map(l => ({ source: l.source, target: l.target, value: l.value,
  lineStyle: { color: l.color, opacity: 0.6, width: 2, curveness: 0.28 } }));

function render(height) {
  const chart = echarts.init(null, null, {
    renderer: 'svg', ssr: true, width: LAY.width, height: height,
  });
  chart.setOption({
    grid: { left: 62, right: 8, top: 8, bottom: LAY.pad_bottom, containLabel: false },
    xAxis: { type: 'value', min: 0, max: LAY.width, show: false },
    yAxis: {
      type: 'value', inverse: true, min: yTop, max: yBottom, interval: stepPx,
      name: 'Ga', axisLabel: { formatter: v => gaOfPy(v).toFixed(1) },
    },
    series: [{ type: 'graph', coordinateSystem: 'cartesian2d', data: nodes,
               links: treeEdges.concat(chordEdges), edgeSymbol: ['none', 'none'] }],
  });
  const svg = chart.renderToSVGString();
  // echarts SVG text: attribute order varies and the position may sit in a
  // transform, so parse each <text> generically instead of assuming a layout
  const labels = {};
  const reText = /<text([^>]*)>([^<]*)<\/text>/g;
  let mm;
  while ((mm = reText.exec(svg)) !== null) {
    const attrs = mm[1], txt = mm[2].trim();
    if (!/^\d\.\d$/.test(txt)) continue;
    let y = null;
    const my = attrs.match(/\by="([-\d.]+)"/);
    if (my) y = parseFloat(my[1]);
    if (y === null) {
      const mt = attrs.match(/transform="[^"]*translate\(\s*[-\d.]+[ ,]+([-\d.]+)/);
      if (mt) y = parseFloat(mt[1]);
    }
    const mdy = attrs.match(/\bdy="([-\d.]+)"/);
    if (y !== null && mdy) y += parseFloat(mdy[1]);
    if (y !== null) labels[txt] = y;
  }
  return { svg, labels, nLabels: Object.keys(labels).length };
}

const baseH = LAY.height;
const tallH = Math.round((LAY.height - LAY.pad_bottom) * 2 + LAY.pad_bottom);
const r1 = render(baseH);
const r2 = render(tallH);

const svg = r1.svg;
const count = tag => (svg.match(new RegExp('<' + tag, 'g')) || []).length;
const texts = (svg.match(/<text[^>]*>([^<]*)</g) || []).map(s => s.replace(/.*>/, '').replace('<', ''));
console.log('svg bytes      :', svg.length);
console.log('path elements  :', count('path'));
console.log('text elements  :', count('text'));
const gaLabels = texts.filter(t => /^\d\.\d$/.test(t));
console.log('Ga axis labels :', gaLabels.join(' '));

// ruler spacing must scale with the canvas exactly like the tree does
function spacing(labels) {
  const a = labels['0.0'], b = labels['4.5'];
  return (a === undefined || b === undefined) ? null : Math.abs(a - b);
}
const s1 = spacing(r1.labels), s2 = spacing(r2.labels);
const ratio = (s1 && s2) ? s2 / s1 : null;
console.log('\ncanvas %d -> ruler 0.0..4.5 span %s px', baseH, s1 && s1.toFixed(1));
console.log('canvas %d -> ruler 0.0..4.5 span %s px', tallH, s2 && s2.toFixed(1));
console.log('ruler span ratio: %s (canvas plot area doubled)', ratio && ratio.toFixed(4));

const ok = count('path') > 1000 && gaLabels.length >= 5 && ratio && Math.abs(ratio - 2) < 0.02;
console.log(ok ? '\nPASS: cartesian graph renders, Ga axis is in the same panel, and the ruler scales 1:1 with the plot area'
               : '\nFAIL: panel blank, axis missing, or ruler does not scale with the tree');
process.exit(ok ? 0 : 1);
