#!/usr/bin/env node
// Run with Node and Playwright Chromium. Set HGTSTART_BROWSER_CHANNEL=chrome
// to use a local Chrome installation instead of Playwright's Chromium.
'use strict';
const assert = require('node:assert/strict');
const {execFileSync} = require('node:child_process');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const {pathToFileURL} = require('node:url');
const {chromium} = require('playwright');

async function test(dir, browser) {
  const write = (file, text) => fs.writeFileSync(path.join(dir, file), text);
  const q = 'Query--Group--Species.WP_001.1@@1';
  const other = 'Reference--Group--Other.WP_001.1@@2';
  const base = '(' + other + ':1,' + q + ':2);';
  const duplicate = '((' + q + ':1,ref:1):2,(' + q + ':3,x:1,y:1,z:1):1);';
  const missing = '(' + other + ':1,ref:1);';
  write('HGT_final_info.txt', '#GeneName\tShortname\tRootedTree\tRootAlternatives\n' +
        q + '\tWP_001.1\tsaved.nwk\troots.nwk\n');
  write('saved.nwk', base);
  write('roots.nwk', duplicate + '\n' + missing + '\n');
  write('old.html', '<html></html>');
  fs.mkdirSync(path.join(dir, 'Functional_enrichment/annotation'), {recursive:true});
  write('Functional_enrichment/annotation/annotation_report.json',
        JSON.stringify({records:[{query:'WP_001.1', hit:{accession:'P12345'}}]}));
  execFileSync('python3', [path.resolve(__dirname, '../lib/report_interactive.py'),
    '--workdir', dir, '--existing-report', 'old.html', '--output', 'report.html',
    '--receipt', 'receipt.json'], {cwd:dir});
  const page = await browser.newPage();
  await page.context().setOffline(true);
  await page.goto(pathToFileURL(path.join(dir, 'report.html')).href);
  assert.equal(await page.locator('td[data-field="SwissProtStatus"] a').getAttribute('href'),
               'https://www.uniprot.org/uniprotkb/P12345/entry');
  await page.click('[data-action="tree"]');
  const check = async (nwk, matches, red, notice) => {
    const view = await page.evaluate(label => {
      const svg = document.querySelector('#tree-canvas svg');
      const marked = [...svg.querySelectorAll('circle[fill="#c24134"]')];
      return [window.HGTReport.state.nwk,
        [...svg.querySelectorAll('circle')].filter(c => c.__data__.data.name === label).length,
        marked.map(c => [c.__data__.data.name, c.__data__.data.attribute]),
        svg.querySelectorAll('text[fill="#c24134"]').length];
    }, q);
    assert.deepEqual(view, [nwk, matches, red, red.length]);
    assert.match(await page.locator('#root-note').innerText(), notice);
  };
  await check(base, 1, [[q,'2']], /^(?!.*first matching)/);
  await page.selectOption('#root-choice','0');
  await check(duplicate, 2, [[q,'1']], /first matching tip/);
  await page.click('#tree-expand');
  await page.click('#tree-focus');
  await check(duplicate, 2, [[q,'1']], /first matching tip/);
  await page.selectOption('#root-choice','1');
  await check(missing, 0, [], /No exact query label/);
  await page.click('#tree-reset');
  await check(base, 1, [[q,'2']], /^(?!.*first matching)/);
  console.log('Query highlight, duplicate labels, alternatives, reset and annotation links passed.');
}

(async () => {
  const browser = await chromium.launch({channel:process.env.HGTSTART_BROWSER_CHANNEL});
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'hgtstart-viewer-'));
  try { await test(dir, browser); }
  finally { await browser.close(); fs.rmSync(dir, {recursive:true, force:true}); }
})().catch(error => { console.error(error); process.exitCode=1; });
