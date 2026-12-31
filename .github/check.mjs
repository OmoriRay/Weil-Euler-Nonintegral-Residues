import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { closeSync, openSync, readFileSync, readdirSync, unlinkSync, writeFileSync } from 'node:fs';
import { resolve } from 'node:path';
import { inflateSync } from 'node:zlib';

const editions = ['main', 'tlms-submission'];
const version = 'v5.0.0';
const mutations = 462 + 503;
const read = file => readFileSync(file, 'utf8');
function asciiTree(dir) {
  for (const entry of readdirSync(dir, { withFileTypes: true })) {
    if (entry.name === '.git') continue;
    const path = dir + '/' + entry.name;
    if (entry.isDirectory()) asciiTree(path);
    else {
      assert(entry.isFile(), path);
      assert(!readFileSync(path).some(b => b > 127), 'Non-ASCII bytes in ' + path);
    }
  }
}

function run(command, args, cwd, log) {
  const fd = openSync(log, 'w');
  let result;
  try {
    result = spawnSync(command, args, {
      cwd, stdio: ['ignore', fd, fd],
      env: { ...process.env, FONTCONFIG_FILE: resolve('.github/fonts.conf') }
    });
  } finally {
    closeSync(fd);
  }
  if (result.error) throw result.error;
  const output = read(log);
  process.stdout.write(output);
  assert.equal(result.status, 0, command + ' failed, see ' + log);
  assert.doesNotMatch(output, /warning:|error:|(?:over|under)full \\[hv]box/i);
  unlinkSync(log);
  return output;
}

// Tectonic 0.17 writes Flate streams and a single full cross-reference stream.
// Wrap the compressed bytes losslessly. Only physical offsets change.
function asciiPdf(path, pages) {
  const data = readFileSync(path);
  const raw = data.toString('latin1');
  const start = Number(/startxref\s+(\d+)\s+%%EOF\s*$/.exec(raw)[1]);
  function stream(offset) {
    const end = raw.indexOf('\nstream\n', offset);
    assert(end > offset);
    const header = raw.slice(offset, end);
    const length = Number(/\/Length (\d+)/.exec(header)[1]);
    const bytes = data.subarray(end + 8, end + 8 + length);
    assert(raw.startsWith('\nendstream\nendobj', end + 8 + length));
    return { header, bytes };
  }
  const xref = stream(start);
  assert.match(xref.header, /\/Type\/XRef/);
  assert.doesNotMatch(xref.header, /\/Index|\/Prev/);
  const table = inflateSync(xref.bytes);
  const [, a, b, c] = /\/W\[(\d+) (\d+) (\d+)\]/.exec(xref.header).map(Number);
  const width = a + b + c;
  assert.equal(table.length, width * Number(/\/Size (\d+)/.exec(xref.header)[1]));
  let pdf = '%PDF-1.5\n';
  let count = 0;
  function emit(header, bytes, compressed) {
    const hex = bytes.toString('hex').match(/.{1,100}/g).join('\n') + '>';
    assert.match(header, /\/Filter\/FlateDecode/);
    pdf += header.replace('/Filter/FlateDecode', compressed ?
      '/Filter[/ASCIIHexDecode/FlateDecode]' : '/Filter/ASCIIHexDecode')
      .replace(/\/Length \d+/, '/Length ' + hex.length);
    pdf += '\nstream\n' + hex + '\nendstream\nendobj\n';
  }
  const offsets = [];
  for (let i = 0; i < table.length; i += width) {
    if (table.readUIntBE(i, a) !== 1) continue;
    const offset = table.readUIntBE(i + a, b);
    assert(raw.startsWith(i / width + ' 0 obj\n', offset));
    if (offset === start) continue;
    const { header, bytes } = stream(offset);
    if (header.includes('/Type/ObjStm')) {
      count += inflateSync(bytes).toString('latin1').match(/\/Type\s*\/Page\b/g)?.length ?? 0;
    }
    table.writeUIntBE(pdf.length, i + a, b);
    offsets.push([pdf.length, bytes]);
    emit(header, bytes, true);
  }
  assert.equal(count, pages);
  const newStart = pdf.length;
  table.writeUIntBE(newStart, parseInt(xref.header, 10) * width + a, b);
  emit(xref.header, table, false);
  pdf += 'startxref\n' + newStart + '\n%%EOF\n';
  assert.doesNotMatch(pdf, /[^\x00-\x7f]/);
  for (const [offset, bytes] of [...offsets, [newStart, table]]) {
    const pos = pdf.indexOf('\nstream\n', offset) + 8;
    const len = Number(/\/Length (\d+)/.exec(pdf.slice(offset, pos))[1]);
    assert(pdf.startsWith('>\nendstream', pos + len - 1));
    assert(Buffer.from(pdf.slice(pos, pos + len - 1).replace(/\s/g, ''), 'hex').equals(bytes));
  }
  writeFileSync(path, pdf, 'ascii');
}

const main = readFileSync('paper/main.tex');
assert(main.equals(readFileSync('paper/tlms-submission.tex')), 'Editions differ');
assert(!main.some(b => b > 127), 'Non-ASCII TeX source');
const source = main.toString('ascii');
assert(!source.includes('\r'), 'Use LF in both editions');
assert.deepEqual([...source.matchAll(/\\begin\{theorem\}\\label\{thm:([A-Z])\}/g)]
  .map(m => m[1]), [...'ABCDEFGH']);
for (const label of ['eq:joint', 'eq:deficient', 'eq:hausdorff', 'eq:shortfall']) {
  assert(source.includes('\\label{' + label + '}'), label);
  assert(source.includes('\\eqref{' + label + '}'), label);
}
assert.match(source, /% BEGIN_DISCLOSURE\s+\\paragraph\{Methodology and AI Assistance Disclosure\}[^%]+% END_DISCLOSURE/);
assert.match(source, /% BEGIN_DISCLOSURE[^%]*OpenAI Codex[^%]*omoriray is\s+the sole author and takes full responsibility[^%]*% END_DISCLOSURE/);
assert.deepEqual(source.match(/\\author\{[^}]*\}/g), ['\\author{omoriray}']);
assert(source.includes('\\usepackage[hypertexnames=false]{hyperref}'));
assert.doesNotMatch(source, /verify\\?_certificates|scripts[\\/]|\.github[\\/]/i);
const zenodo = JSON.parse(read('.zenodo.json'));
assert.deepEqual(zenodo.creators, [{ name: 'omoriray' }]);
assert.equal(zenodo.version, version);
assert(zenodo.description.includes('symmetric powers'));
const citation = read('CITATION.cff');
assert(citation.includes('Please cite the ' + version + ' preprint'));
assert.match(citation, /^  year: 2027$/m);
assert.deepEqual([...citation.matchAll(/^[ \t]*- name: "([^"]+)"/gm)].map(m => m[1]),
  ['omoriray', 'omoriray']);
assert.deepEqual([...citation.matchAll(/^[ \t]*title: "([^"]+)"/gm)].map(m => m[1]),
  [zenodo.title, zenodo.title]);
assert.deepEqual([...citation.matchAll(/^[ \t]*version: "([^"]+)"/gm)].map(m => m[1]),
  [version, version]);
assert(source.includes('pdfauthor={omoriray}'));
assert(source.includes('pdftitle={' + zenodo.title + '}'));
assert(source.includes('pdfsubject={Preprint ' + version + '}'));
assert(source.includes('(' + version + ')}'));
assert(source.includes('\\date{January 1, 2027 (' + version + ')}'));
const readme = read('README.md');
assert(readme.startsWith('# ' + zenodo.title + '\n'));
assert(readme.includes('**Preprint ' + version + '**'));
assert(readme.includes('## Reproduce ' + version));
assert(readme.includes('reports 15 groups'));
assert(readme.includes('all ' + mutations + ' negative mutations'));
assert(source.includes('The ' + mutations + ' negative tests'));
const keys = pattern => [...source.matchAll(pattern)].map(m => m[1]);
const labels = keys(/\\(?:label|bibitem)\{([^}]+)\}/g);
assert.equal(labels.length, new Set(labels).size);
const bibliography = keys(/\\bibitem\{([^}]+)\}/g);
const citations = keys(/\\cite(?:\[[^\]]*\])?\{([^}]+)\}/g)
  .flatMap(group => group.split(',').map(key => key.trim()));
for (const key of citations) assert(bibliography.includes(key), key);
for (const key of ['BR', 'And', 'Andiles', 'GI', 'Laurent', 'AL']) {
  assert(citations.includes(key), key);
}
for (const key of keys(/\\(?:ref|eqref|pageref|cite)(?:\[[^\]]*\])?\{([^}]+)\}/g)) {
  for (const item of key.split(',')) assert(labels.includes(item.trim()), key);
}
const result = run('python', ['-I', '-B', 'scripts/verify_certificates.py'], '.', '.github/python.log');
const reports = result.trim().split(/\r?\n/);
const summary = reports.pop();
assert.equal(reports.length, 15);
assert.equal(reports.filter(line => !line.startsWith('PASS H:')).length, 14);
assert.equal(reports.at(-1), 'PASS H: 496 moment and atom tests, 4 invalid sequences, 11373 mesh points, 503 mutations caught');
assert(reports.every(line => line.startsWith('PASS ')));
assert(summary.startsWith('PASS ' + version + ': all finite certificates'));
assert(summary.endsWith(', ' + mutations + ' mutations caught'));
const counts = editions.map(name => {
  run('tectonic', ['--color', 'never', '--keep-logs', name + '.tex'], 'paper', '.github/build.log');
  const log = 'paper/' + name + '.log';
  const tex = read(log);
  assert.doesNotMatch(tex, /^!|(?:over|under)full \\[hv]box|(?:warning|error):|missing character:|undefined (?:references|citations)|multiply defined/im);
  const pages = Number(/Output written on .*?\.xdv \((\d+) pages?[,)]/.exec(tex)[1]);
  assert(pages > 0);
  asciiPdf('paper/' + name + '.pdf', pages);
  unlinkSync(log);
  console.log(name + ': ' + pages + ' pages, clean logs, verified PDF streams');
  return pages;
});
assert.equal(counts[0], counts[1]);
asciiTree('.');
console.log('PASS ' + version + ' metadata, ASCII, references, identical editions and page counts');
