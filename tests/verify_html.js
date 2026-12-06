#!/usr/bin/env node
/*
 * verify_html.js — verify that a generated single-file HTML actually RENDERS.
 *
 * Why this exists: a corrupted embedded ECharts bundle still passes
 * "file size > 0", "CJK == 0" and even "node --check on the custom script",
 * yet every chart comes out blank in the browser. This script extracts the
 * embedded vendor bundle, checks it parses, and renders a probe chart through
 * ECharts SSR so a broken bundle fails loudly.
 *
 * usage:  node verify_html.js <generated.html> [...more.html]
 * exit 0 = all good, exit 1 = at least one file is broken
 */
'use strict';
const fs = require('fs');
const os = require('os');
const path = require('path');
const vm = require('vm');

function extractScripts(html) {
  const out = [];
  const re = /<script>([\s\S]*?)<\/script>/g;
  let m;
  while ((m = re.exec(html)) !== null) out.push(m[1]);
  return out;
}

function findVendor(scripts) {
  for (const s of scripts) {
    if (s.includes('registerLocale') && s.includes('version:"5')) return s;
  }
  return null;
}

function findCustom(scripts) {
  for (const s of scripts) if (s.includes('const DATA')) return s;
  return null;
}

function probe(vendorSrc) {
  // Load the bundle the same way a browser/CommonJS host would (as a script,
  // not a module), then render a probe chart via SSR and count real SVG
  // primitives. exports and module.exports must be the SAME object, otherwise
  // the UMD wrapper attaches the API where we do not look for it.
  const exp = {};
  const sandbox = { module: { exports: exp }, exports: exp, console, process,
                    setTimeout, clearTimeout, setInterval, clearInterval };
  sandbox.window = sandbox;
  sandbox.global = sandbox;
  sandbox.globalThis = sandbox;
  sandbox.self = sandbox;
  vm.createContext(sandbox);
  new vm.Script(vendorSrc, { filename: 'embedded-echarts.js' }).runInContext(sandbox);
  const echarts = [exp, sandbox.module.exports, sandbox.echarts]
    .find(o => o && typeof o.init === 'function');
  if (!echarts) throw new Error('embedded bundle exposes no echarts.init');
  const chart = echarts.init(null, null, { renderer: 'svg', ssr: true, width: 600, height: 400 });
  chart.setOption({
    xAxis: { type: 'value', name: 'X' },
    yAxis: { type: 'value', name: 'Y' },
    series: [
      { type: 'line', symbol: 'none', areaStyle: {}, data: [[0, 1], [1, 2], [2, 1.5]] },
      { type: 'scatter', symbolSize: 4, data: [[0.5, 1.2], [1.5, 1.8]] },
    ],
  });
  const svg = chart.renderToSVGString();
  return {
    version: echarts.version,
    paths: (svg.match(/<path/g) || []).length,
    texts: (svg.match(/<text/g) || []).length,
  };
}

let bad = 0;
for (const file of process.argv.slice(2)) {
  const name = path.basename(file);
  let html;
  try {
    html = fs.readFileSync(file, 'utf8');
  } catch (e) {
    console.log(`FAIL ${name}: cannot read (${e.message})`);
    bad++;
    continue;
  }
  const scripts = extractScripts(html);
  const vendor = findVendor(scripts);
  const custom = findCustom(scripts);
  const problems = [];

  if (!vendor) problems.push('no embedded echarts bundle found');
  if (!custom) problems.push('no custom chart script (const DATA) found');

  // 1) both scripts must parse
  for (const [label, src] of [['vendor', vendor], ['custom', custom]]) {
    if (!src) continue;
    try {
      new vm.Script(src, { filename: label });
    } catch (e) {
      problems.push(`${label} script does not parse: ${e.message.split('\n')[0]}`);
    }
  }

  // 2) the bundle must actually render primitives
  let rendered = null;
  if (vendor && !problems.length) {
    try {
      rendered = probe(vendor);
      if (rendered.paths < 5) problems.push(`bundle rendered only ${rendered.paths} paths`);
    } catch (e) {
      problems.push(`bundle cannot render: ${e.message.split('\n')[0]}`);
    }
  }

  // 3) payload must not be empty
  const m = /const DATA = ([\s\S]*?);\n/.exec(html);
  if (m) {
    const raw = m[1].trim();
    if (raw === '{}' || raw === '[]') problems.push('DATA payload is empty');
  }

  // 4) output must contain no CJK
  const cjk = (html.match(/[\u4e00-\u9fff]/g) || []).length;
  if (cjk) problems.push(`${cjk} CJK characters present`);

  if (problems.length) {
    console.log(`FAIL ${name}`);
    for (const p of problems) console.log(`       - ${p}`);
    bad++;
  } else {
    console.log(`OK   ${name}  echarts=${rendered.version} paths=${rendered.paths} ` +
                `texts=${rendered.texts} cjk=0`);
  }
}
process.exit(bad ? 1 : 0);
