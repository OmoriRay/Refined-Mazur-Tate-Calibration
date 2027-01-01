import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import {
  closeSync, existsSync, mkdtempSync, openSync, readFileSync, readdirSync,
  rmdirSync, unlinkSync, writeFileSync,
} from 'node:fs';
import { resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { deflateSync, inflateSync } from 'node:zlib';

process.chdir(fileURLToPath(new URL('../', import.meta.url)));
const title = 'Cyclotomic Calibration, Integral Obstructions, and Tame Contact Normalization for Refined Mazur--Tate Elements';
const author = 'omoriray';
const release = '3.2.0';
const conceptDoi = '10.5281/zenodo.25701587';
const previousDoi = '10.5281/zenodo.25701588';
const date = 'January 1, 2027';
const repository = 'https://github.com/OmoriRay/Refined-Mazur-Tate-Calibration';
const editions = ['main', 'tlms-submission'];
const refresh = process.argv.includes('--refresh');
const read = path => readFileSync(path, 'latin1');
const privateDirs = new Set(['\u8c03\u7814', '\u8349\u7a3f', '\u5ba1\u7a3f']);
const build = mkdtempSync('.build-');
process.env.FONTCONFIG_FILE = resolve('.github/fonts.conf');
process.env.SOURCE_DATE_EPOCH = '1798502400';

// Real descriptors also work where Windows disallows creation of named pipes.
function run(command, args) {
  const path = build + '/process.log';
  const fd = openSync(path, 'w');
  let child;
  try {
    child = spawnSync(command, args, { stdio: ['ignore', fd, fd], windowsHide: true });
  } finally {
    closeSync(fd);
  }
  if (child.error) throw child.error;
  const output = readFileSync(path, 'utf8');
  assert.equal(child.status, 0, command + ' failed\n' + output);
  return output;
}

function checkAscii(path, data) {
  assert.doesNotMatch(path, /[^\x20-\x7e]/, 'Non-ASCII path ' + path);
  assert.doesNotMatch(data, /[^\t\n\r\x20-\x7e]/, 'Non-ASCII data in ' + path);
}

function scan(dir = '') {
  let count = 0;
  for (const entry of readdirSync(dir || '.', { withFileTypes: true })) {
    const name = entry.name;
    if (!dir && (name === '.git' || privateDirs.has(name))) continue;
    // Ignore local build and Python scratch directories. Tracked paths are
    // always checked separately, even when they match an ignore pattern.
    if (!dir && entry.isDirectory() && /^(?:\.build(?:-.*)?|tmp[a-z0-9_]{8})$/.test(name)) continue;
    const path = dir + name;
    checkAscii(path, '');
    if (entry.isDirectory()) count += scan(path + '/');
    else {
      assert(entry.isFile(), path);
      checkAscii(path, read(path));
      count++;
    }
  }
  return count;
}

function checkSources() {
  const meta = JSON.parse(read('.zenodo.json'));
  assert.equal(meta.title, title);
  assert.equal(meta.version, release);
  assert.deepEqual(meta.creators, [{ name: author }]);
  assert(!meta.contributors && !meta.doi);
  const cff = read('CITATION.cff').replaceAll('\r\n', '\n');
  assert.deepEqual(cff.match(/^ *authors:\n(?: +- .*\n)+/gm),
    ['authors:\n  - family-names: "omoriray"\n', '  authors:\n    - family-names: "omoriray"\n']);
  assert.equal(cff.split('title: "' + title + '"').length, 3);
  assert(cff.includes('\nversion: "' + release + '"\n'));
  const notice = 'Preprint v' + release + ', ' + date + '.';
  const readme = read('README.md');
  assert(readme.startsWith('# ' + title));
  assert.equal(meta.publication_type, 'preprint');
  assert.equal(meta.publication_date, '2027-01-01');
  assert(meta.related_identifiers.some(x => x.identifier === repository));
  assert(cff.includes('\ndate-released: ' + meta.publication_date + '\n'));
  assert(cff.includes('\npreferred-citation:\n  type: unpublished\n'));
  const [year, month] = meta.publication_date.split('-').map(Number);
  const preferred = cff.split('\npreferred-citation:\n')[1];
  assert(preferred.includes('\n  year: ' + year + '\n  month: ' + month + '\n'));
  assert.doesNotMatch(cff, /^ *doi:/m, 'No version DOI assigned');
  assert(cff.includes(`\nidentifiers:\n  - type: doi\n    value: "${conceptDoi}"\n`));
  assert(readme.includes(`Concept DOI [${conceptDoi}](https://doi.org/${conceptDoi})`));
  assert(readme.includes(`v1.0.0 DOI [${previousDoi}](https://doi.org/${previousDoi})`));
  for (const data of [readme, cff, read('.zenodo.json')]) {
    assert(data.includes('Zenodo will assign the v' + release + ' version DOI upon release.'));
    assert(data.includes(notice) && data.includes(repository));
    assert.doesNotMatch(data, /local preprint|not yet publicly released/i);
  }
  assert.match(read('.gitattributes'), /^\*\.pdf -text\b/m);

  const [main, submission] = editions.map(name => read('paper/' + name + '.tex'));
  assert.match(readme, /SHA-256[^\n]*\n`[0-9a-f]{64}`/);
  assert.doesNotMatch(main, /undefined|[a-f0-9]{64}/i);
  assert.doesNotMatch(main, /\((?:Art|V|GZ)\)/);
  assert(main.includes('\\date{' + date + ' (v' + release + ')}'));
  assert(submission === main, 'TeX editions must be byte-identical');
  assert.deepEqual(main.match(/^% (?:BEGIN|END)_DISCLOSURE$/gm),
    ['% BEGIN_DISCLOSURE', '% END_DISCLOSURE']);
  const note = main.split('% BEGIN_DISCLOSURE')[1].split('% END_DISCLOSURE')[0].replace(/\s+/g, ' ');
  assert.equal(main.split('% BEGIN_DISCLOSURE')[0].split('\\subsection{').length, 2);
  assert.match(main.split('% END_DISCLOSURE')[1], /^\s*\\subsection\{Notation\}/);
  for (const word of ['Methodology and AI Assistance Disclosure', 'OpenAI Codex',
    'sole responsible human author', 'human peer review', 'Lean']) assert(note.includes(word), word);
  assert(meta.description.includes('OpenAI Codex') && meta.description.includes('Section 1.1'));
  assert.doesNotMatch(main, /\.github(?!\.io\/)|check\.mjs|Stage [ABC]|\bthe brief\b/i);
  assert.doesNotMatch(main, /scripts\/|build\/|\.py\b|\.mjs\b/i);
  for (const word of ['Tier-0', 'Tier-1']) assert(main.includes(word));
  assert(main.includes('\\subjclass[2020]{Primary 11G40, 11G05; Secondary 11R23, 11F67}'));
  assert.doesNotMatch(main, /\\(?:hbadness|vbadness|hfuzz|vfuzz|WarningFilter|sloppy)\b/);
  const tex = main.replace(/(?<!\\)%.*/g, '');
  assert.match(tex, /\\usepackage\[[^\]]*\bhypertexnames=false\b[^\]]*\]\{hyperref\}/);
  assert(tex.includes('\\tableofcontents'));
  const matches = re => Array.from(tex.matchAll(re), m => m[1]);
  assert.deepEqual(matches(/\\author\{([^}]+)\}/g), [author]);
  assert.deepEqual(matches(/\\title\[[^\]]+\]\{([^}]+)\}/g), [title]);
  const labels = matches(/\\label\{([^}]+)\}/g);
  const refs = matches(/\\(?:eqref|ref|pageref)\{([^}]+)\}/g);
  assert.equal(labels.length, new Set(labels).size);
  assert.deepEqual(refs.filter(k => !labels.includes(k)), []);
  assert.deepEqual(matches(/\\begin\{theorem\}.*?\\label\{thm([A-Z])\}/g), [...'ABCDEF']);
  assert.equal(matches(/\\begin\{(theorem)\}/g).length, 6);
  for (const key of ['MS', 'Kato', 'SW', 'Colmez', 'PR']) assert(tex.includes('\\bibitem{' + key + '}'));
  assert.equal(matches(/\\begin\{(proof)\}/g).length,
    matches(/\\begin\{(theorem|proposition|lemma|corollary)\}/g).length);
  const keys = matches(/\\bibitem\{([^}]+)\}/g);
  const cites = matches(/\\cite(?:\[[^\]]+\])?\{([^}]+)\}/g).flatMap(s => s.split(','));
  assert.deepEqual(keys.sort(), [...new Set(cites)].sort());
  console.log('Editions: identical sources and disclosure; metadata PASS');
  console.log('Paper: theorems A-F, ' + keys.length + ' cited entries');
}

function certificateTables(records) {
  const names = { '37a1': '37a1', B: 'B', '65a1': '65a1', G: 'G',
    '389a1': '389a1', F1: 'F_1', '2.2 singular F1': 'F_1', J: 'J', K: 'K' };
  const tables = { global: [], tame: [], local: [], symbols: [], wild: [],
    supersingular: [], anomalous: [], second: [], reductions: [], first3: [], second3: [],
    twists: [], iwasawa: [], manin: [] };
  const row = (...fields) => fields.join(' & ') + ' \\\\';
  const matrix = C => C.length === 1 ? C[0][0] :
    '\\mat{' + C[0][0] + '}{' + C[0][1] + '}{' + C[1][1] + '}';
  const curve = item => {
    assert(Object.hasOwn(names, item.test), 'Unknown curve label for ' + item.test);
    return '$' + names[item.test] + '$';
  };
  const tuple = v => '$(' + v.join(',') + ')$';
  const interval = v => '$[' + v.join(',') + ']$';
  let vector, modelLabel, manin, symbolCount = 0;
  for (const x of records) {
    if (['arithmetic tower', 'supersingular', 'anomalous'].includes(x.test)) {
      const label = curve(records.find(y => y.N === x.N && y.rank_input > 0));
      if (x.test === 'arithmetic tower') {
        tables.second.push(row(label, x.p, x.r, x.size, x.leading));
      } else if (x.test === 'supersingular') {
        tables.supersingular.push(row(label, x.p, x.symbols, tuple(x.diag), x.det, x.raw, x.u));
      } else {
        tables.anomalous.push(row(label, x.q, x.g, x.j, x.b, tuple(x.diag), x.det,
          x.factor, tuple(x.slice.slice(3, 6)), x.c, x.u));
      }
    }
    if (x.rank_input !== undefined) modelLabel = curve(x);
    if (x.test === 'Manin') manin = x;
    if (x.test === 'normalization') {
      assert.equal(manin.eigendimension, 1);
      tables.manin.push(row(modelLabel, manin.sign === 1 ? '$+$' : '$-$', manin.dimension,
        '$' + manin.Hecke.join(',') + '$', x.denominator, '$' + x.scale + '$'));
    }
    if (x.test === 'ordinary at three') {
      const label = curve(records.find(y => y.N === x.N && y.rank_input > 0));
      tables.iwasawa.push(row(label.slice(1, -1), x.lower, '(' + x.mu + ',' + x.lam + ')',
        x.unit, x.lower === 1 ? '(T)' : '(T^' + x.lower + ')'));
      const reductions = x.reductions.map(tuple);
      if (x.N === 65) reductions.push('--');
      tables.reductions.push(row(label, ...reductions));
      tables.first3.push(row(label, tuple(x.doubled), tuple(x.first.raw), tuple(x.first.coeff)));
      tables.second3.push(row(label, tuple(x.second.raw), tuple(x.second.stabilized), tuple(x.second.coeff)));
    }
    if (x.test === 'split twist') {
      tables.twists.push(row('$' + x.d + '$', interval(x.central_1e12), interval(x.ratio_1e12)));
    }
    if (x.test === 'global') {
      const model = records.find(y => y.N === x.N && y.rank_input > 0);
      tables.global.push(row(curve(model), x.search_bound, ...[x.regulator_1e4,
        x.leading_1e4, x.relative_1e4].map(interval)));
    }
    if (x.test === 'symbols') vector = x.first_half;
    if (x.test === 'cyclotomic' || x.local || x.test === '2.2 singular F1') {
      const label = x.q ? curve(x) : curve(records.find(y => y.N === x.N && y.rank_input > 0));
      const half = vector.map(v => {
        const [a, b = 1] = v.split('/').map(Number);
        return (x.test === 'B' ? 6 : 2) * a / b;
      });
      assert(half.every(Number.isInteger));
      symbolCount += half.length;
      const m = x.q ? x.q : x.p ** 2;
      for (let i = 0; i < half.length; i += 14) {
        tables.symbols.push(row(i ? '' : label, i ? '' : m, i + 1,
          '$' + half.slice(i, i + 14).join(',') + '$'));
      }
      if (x.test === 'cyclotomic') {
        tables.wild.push(row(label, x.p, x.n, '$(' + x.bins.join(',') + ')$',
          '$' + matrix(x.D) + '$', x.det, x.F_cyc, x.euler, x.u ?? '--'));
      }
    }
    if (x.local || x.test === '2.2 singular F1') {
      const name = curve(x);
      tables.tame.push(row(name, x.l, x.q, x.g, x.n, '$' + x.aq + '$',
        x.b, '$' + (x.moment) + '$', x.leading, x.det, x.u ?? '--'));
      for (const y of x.local ?? [x]) {
        tables.local.push(row(name, x.q, '$(' + y.U.join(',') + ')$',
          y.psi, y.miller, y.W, y.logW, y.C));
      }
    }
  }
  assert.equal(symbolCount, 331);
  return Object.fromEntries(Object.entries(tables).map(([key, lines]) => [key, lines.join('\n')]));
}

function checkCertificates(output) {
  const records = output.split(/\r?\n/).map(line => JSON.parse(line));
  const results = type => records.filter(x => x.test === type);
  const summary = records.at(-1);
  assert.equal(summary.test, 'summary');
  for (const flag of ['curves_pass', 'manuscript_pass', 'sharpness_pass', 'cyclotomic_pass', 'extensions_pass',
    'cubic_pass', 'iwasawa_pass', 'normalization_pass']) {
    assert.equal(summary[flag], true, flag);
  }
  const mutations = results('mutations caught')[0];
  assert.equal(mutations.count, 47);
  assert.equal(mutations.cases.length, mutations.count);
  assert.equal(new Set(mutations.cases).size, mutations.count);
  const cubic = results('cubic rigidity');
  assert.deepEqual(cubic.map(x => [x.matrices, x.singular, x.monomials, x.rank, x.dimension,
    x.cases, x.exact, x.multiples, x.nonproportional]), [[27, 9, 17, 9, 8, 6561, 18, 2, 16]]);
  assert.deepEqual(cubic.map(x => [x.odd, x.pairs, x.separating, x.triples]), [[16, 324, 18, 18]]);
  assert.deepEqual(results('exceptional mixed').map(x => [x.p, x.d, x.functions, x.tests]),
    [[3, 1, 4, 36], [5, 1, 8, 200], [7, 1, 12, 588], [3, 2, 18, 1458]]);
  assert.deepEqual(results('ordinary precision').map(x => x.witnesses), [36]);
  assert.deepEqual(results('ordinary at three').map(x => [x.N, x.inertia, x.discriminant,
    x.first.alpha, x.second.alpha, x.lower, x.upper, x.mu, x.lam, x.unit]), [
    [65, [5, 1], -7, 1, 4, 1, 1, 0, 1, 8],
    [389, [389, 1], -4, 1, 4, 2, 2, 0, 2, 8],
  ]);
  assert.deepEqual(results('split twist').map(x => x.d), [-4, -11]);
  assert.deepEqual(results('rank one normalization').map(x => [x.N, x.ratio_1e12, x.sigma,
    x.log_gamma, x.alpha, x.euler, x.A1, x.derivative, x.height, x.unit_ratio]),
    [[37, [992029429917, 1008351822197], 34, 55, 13, 1, 21, 30, 30, 1]]);
  assert.deepEqual(results('parity limits').map(x => [x.p, x.even, x.odd]), [[17, 0, 140]]);
  assert.deepEqual(results('tower').map(x => [x.basis, x.overlap, x.divided_overlap]),
    [[9, 3, 2], [25, 5, 4], [49, 7, 6], [27, 9, 8]]);
  assert.deepEqual(results('tower').map(x => x.smith),
    [[6, 2, 1], [20, 4, 1], [42, 6, 1], [18, 6, 2, 1]]);
  assert.deepEqual(results('jet precision').map(x => x.cases), [180, 468, 900]);
  assert.deepEqual(results('projection costs').map(x => [x.p, x.cases, x.zeros]),
    [[3, 6, 4], [5, 10, 0], [7, 7, 0]]);
  assert.deepEqual(results('arithmetic tower').map(x => x.leading), [8, 8, 21, 24, 0]);
  assert.deepEqual(results('supersingular').map(x => x.raw), [4, 13, 43]);
  assert.deepEqual(results('mixed supersingular').map(x =>
    [x.q, x.direct, x.inverse, x.cases, x.zeros]), [[103, 10, 7, 289, 17]]);
  assert.deepEqual(results('anomalous').map(x => [x.q, x.slice.length, x.c, x.u]),
    [19, 73, 7, 61].map(q => [q, 9, 2, 1]));
  assert.equal(results('global').length, 6);
  const glue = results('integral gluing').find(x => x.l === 7);
  assert.equal(glue.image, '79792266297612001');
  assert.equal(glue.units, '68393371112238858');
  assert.deepEqual(results('augmentation filtration').map(x => x.ranks),
    [[2, 3, 4, 4, 4], [2, 3, 4, 5, 6, 6]]);
  assert.equal(records.filter(x => x.rank_input !== undefined).length, 8);
  assert.deepEqual(results('cyclotomic').map(x => x.u), [1, null, 1, 2]);
  assert.deepEqual(results('uniformizer division').map(x => x.cases), [13, 21, 29]);
  assert.equal(results('2.2 singular F1')[0].C, 0);
  assert.equal(results('K sublattice')[0].rejected_u, 4);
  const main = read('paper/main.tex');
  const witnesses = results('image').filter(x => [17, 19, 107].includes(x.l));
  assert.deepEqual(witnesses.map(x => x.l), [17, 19, 107]);
  const pairs = witnesses.map(x => '(' + x.multiplicative + ',' + x.irreducible + ')');
  assert(main.includes('are $' + pairs.join(',') + '$, respectively.'), 'Supersingular witnesses');
  const models = main.split('Free basis\\\\\n\\midrule\n')[1].split('\n\\bottomrule')[0]
    .replaceAll(/[$ ]/g, '').split('\n').map(line => line.slice(0, -2).split('&'));
  const tuple = v => '(' + v.join(',') + ')';
  const expected = records.filter(x => x.rank_input !== undefined).map(x =>
    [x.test === 'F1' ? 'F_1' : x.test, x.N, tuple(x.model), x.delta,
      x.Tamagawa, x.torsion, x.Sha_input, x.basis.map(tuple).join(',') || '--'].map(String));
  assert.deepEqual(models.sort(), expected.sort(), 'Models, global invariants and bases');
  const tables = certificateTables(records);
  for (const [key, lines] of Object.entries(tables)) {
    assert(main.includes('% BEGIN_TABLE ' + key + '\n' + lines + '\n% END_TABLE ' + key + '\n'),
      'Incorrect certificate table ' + key);
  }
  console.log('Certificates: 8 curves, ' + (1 + Object.keys(tables).length)
    + ' exact tables, 331 original scaled symbols, 4 ordinary tests');
  console.log('Towers: 4 algebraic, 1548 precision cases, 5 arithmetic second layers');
  console.log('Extensions: 3 supersingular + 289 mixed, parity through layer 3, 4 anomalous levels + 36 mixed');
  console.log('Cubic: 6561 candidates, 18 exact = 2 + 16; ordinary at 3: units 8 mod 9; 37a1: 30 mod 125');
  console.log('Exceptional tests: 18/324 separating pairs, 2282 mixed evaluations, 36 precision witnesses');
  console.log('Projection costs: 23 pairs, 4 raw zeros; 47/47 mutations PASS');
}

// Read only the PDF 1.5 stream layout emitted by Tectonic 0.17.0.
// Stream boundaries come from byte lengths, never from binary sentinel searches.
function parse(bytes, ascii) {
  const raw = bytes.toString('latin1');
  const head = /^%PDF-1\.5\n%[^\n]*\n/.exec(raw);
  const tail = /startxref\n(\d+)\n%%EOF\n?$/.exec(raw);
  assert(head && tail);
  if (ascii) {
    checkAscii('encoded PDF', raw);
    assert.equal(head[0], '%PDF-1.5\n%ASCII\n');
  }
  const streams = new Map();
  let offset = head[0].length;
  const end = '\nendstream\nendobj\n';
  const filter = ascii ? '[/ASCIIHexDecode/FlateDecode]' : '/FlateDecode';
  while (offset < tail.index) {
    const start = raw.indexOf('\nstream\n', offset);
    assert(start > offset);
    const dict = raw.slice(offset, start);
    const id = Number(/^(\d+) 0 obj\n<</.exec(dict)[1]);
    assert(!streams.has(id) && dict.includes('/Filter' + filter + '/Length '));
    const length = Number(/\/Length (\d+)>>$/.exec(dict)[1]);
    const next = start + 8 + length;
    assert(raw.startsWith(end, next), 'PDF stream length mismatch');
    let data = bytes.subarray(start + 8, next);
    if (ascii) {
      const hex = data.toString('ascii').replaceAll('\n', '');
      assert.match(hex, /^(?:[0-9a-f]{2})+>$/);
      data = Buffer.from(hex.slice(0, -1), 'hex');
    }
    streams.set(id, { dict, data, offset, plain: inflateSync(data) });
    offset = next + end.length;
  }
  assert.equal(offset, tail.index);
  const xref = [...streams.values()].at(-1);
  assert.equal(xref.offset, Number(tail[1]));
  assert(xref.dict.includes('/Type/XRef') && !xref.dict.includes('/Index'));
  const [, size, width] = /\/Size (\d+)\/W\[1 (\d+) 2\]/.exec(xref.dict).map(Number);
  assert.equal(xref.plain.length, size * (width + 3));
  const objects = new Map();
  for (const [id, obj] of streams) {
    if (!obj.dict.includes('/Type/ObjStm')) continue;
    const first = Number(/\/First (\d+)/.exec(obj.dict)[1]);
    const content = obj.plain.toString('latin1');
    const slots = content.slice(0, first).trim().split(/\s+/).map(Number);
    assert.equal(slots.length, 2 * Number(/\/N (\d+)/.exec(obj.dict)[1]));
    for (let i = 0; i < slots.length; i += 2) {
      const stop = i + 3 < slots.length ? first + slots[i + 3] : content.length;
      objects.set(slots[i], { parent: id, slot: i / 2,
        text: content.slice(first + slots[i + 1], stop) });
    }
  }
  for (let id = 1; id < size; id++) {
    const i = id * (width + 3);
    const ref = xref.plain.readUIntBE(i + 1, width);
    if (xref.plain[i] === 1) assert.equal(ref, streams.get(id).offset);
    else if (xref.plain[i] === 2) {
      assert.equal(ref, objects.get(id).parent);
      assert.equal(xref.plain.readUInt16BE(i + width + 1), objects.get(id).slot);
    } else assert.equal(xref.plain[i], 0);
  }
  const indirect = (dict, key) => objects.get(Number(
    new RegExp('/' + key + '\\s+(\\d+) 0 R').exec(dict)[1])).text;
  const info = indirect(xref.dict, 'Info');
  for (const [key, value] of [['Title', title.replace('--', '\u2013')], ['Author', author]]) {
    const hex = Buffer.from('\ufeff' + value, 'utf16le').swap16().toString('hex');
    assert(info.includes('/' + key + '<' + hex + '>'), 'PDF ' + key);
  }
  const pages = [];
  function visit(node) {
    if (node.includes('/Type/Pages')) {
      const start = pages.length;
      const children = /\/Kids\[([^\]]+)\]/.exec(node)[1];
      for (const child of children.matchAll(/(\d+) 0 R/g)) visit(objects.get(+child[1]).text);
      assert.equal(pages.length - start, Number(/\/Count (\d+)/.exec(node)[1]));
    } else {
      assert.match(node, /\/Type\/Page\b/);
      const stream = streams.get(Number(/\/Contents\[(\d+) 0 R\]/.exec(node)[1]));
      assert(stream.plain.includes(' BT ') && stream.plain.includes(' ET'));
      pages.push(stream.plain);
    }
  }
  visit(indirect(indirect(xref.dict, 'Root'), 'Pages'));
  assert(pages.length > 0);
  return { streams, pages, xref, width };
}

function encode(pdf) {
  let out = '%PDF-1.5\n%ASCII\n';
  const positions = new Map();
  for (const [id, stream] of pdf.streams) {
    positions.set(id, out.length);
    let data = stream.data;
    if (stream === pdf.xref) {
      // Only direct offsets move. Compressed object slots stay unchanged.
      const table = Buffer.from(stream.plain);
      for (const [number, pos] of positions) {
        const i = number * (pdf.width + 3);
        assert.equal(table[i], 1);
        table.writeUIntBE(pos, i + 1, pdf.width);
      }
      data = deflateSync(table);
    }
    const hex = data.toString('hex').match(/.{1,96}/g).join('\n') + '>';
    out += stream.dict.replace('/Filter/FlateDecode', '/Filter[/ASCIIHexDecode/FlateDecode]')
      .replace(/\/Length \d+>>$/, '/Length ' + hex.length + '>>')
      + '\nstream\n' + hex + '\nendstream\nendobj\n';
  }
  out += 'startxref\n' + [...positions.values()].at(-1) + '\n%%EOF\n';
  checkAscii('PDF', out);
  const buffer = Buffer.from(out, 'ascii');
  const encoded = parse(buffer, true);
  for (const [id, stream] of pdf.streams) {
    if (stream !== pdf.xref) assert(stream.plain.equals(encoded.streams.get(id).plain));
  }
  assert.deepEqual(encoded.pages, pdf.pages);
  return buffer;
}

function compile(name) {
  let previous, pdf;
  for (let pass = 1; pass <= 2; pass++) {
    const chatter = run('tectonic', ['--keep-logs', '--outdir', build, 'paper/' + name + '.tex']);
    const log = read(build + '/' + name + '.log');
    const diagnostics = (chatter + '\n' + log).split(/\r?\n/).filter(line =>
      /^!|\b(?:warning|error):|overfull|underfull|undefined (?:references|citations)|missing character/i.test(line));
    assert.deepEqual(diagnostics, [], name + ' pass ' + pass + '\n' + diagnostics.join('\n'));
    const count = Number(/Output written on [^(]+\((\d+) pages/.exec(log)[1]);
    pdf = parse(readFileSync(build + '/' + name + '.pdf'), false);
    assert.equal(pdf.pages.length, count);
    if (previous) assert.deepEqual(previous, pdf.pages, 'Rebuild mismatch');
    previous = pdf.pages;
  }
  const path = 'paper/' + name + '.pdf';
  let bytes = encode(pdf);
  if (!refresh && existsSync(path)) {
    bytes = readFileSync(path);
    assert.deepEqual(parse(bytes, true).pages, pdf.pages, 'Stale ' + path);
  }
  return { path, bytes, pages: pdf.pages };
}

try {
  checkSources();
  const version = run('tectonic', ['--version']).trim();
  assert.equal(version, 'Tectonic 0.17.0');
  const certificates = run('python', ['-B', 'scripts/verify_certificates.py']).trim();
  checkCertificates(certificates);
  console.log(version + ': two builds per edition');
  const results = editions.map(compile);
  assert.deepEqual(results[0].pages, results[1].pages, 'Edition page mismatch');
  assert(read('README.md').includes('PDFs have ' + results[0].pages.length + ' pages each.'),
    'Update the README page count');
  for (const { path, bytes, pages } of results) {
    if (refresh || !existsSync(path)) writeFileSync(path, bytes);
    assert.deepEqual(parse(readFileSync(path), true).pages, pages);
    console.log(path + ': ' + pages.length + ' pages, ' + bytes.length
      + ' bytes; log, page tree and decoded streams agree');
  }
  console.log('Diagnostics: 0 errors, 0 warnings, 0 Overfull, 0 Underfull, 0 undefined references');
  if (existsSync('.git')) {
    // Windows may run the verifier as a different owner from the checkout.
    // Scope the exception to these two read-only probes of this repository.
    const git = args => run('git', ['-c', 'safe.directory=' + resolve('.').replaceAll('\\', '/'), ...args]);
    const probes = [...privateDirs].map(dir => dir + '/probe.md');
    assert.deepEqual(git(['-c', 'core.quotePath=false', 'check-ignore', ...probes]).trim().split(/\r?\n/), probes);
    for (const path of git(['ls-files', '-z']).split('\0').filter(Boolean)) {
      checkAscii(path, read(path));
    }
  }
  console.log('ASCII: ' + scan() + ' public files; PDF round trips and page equality PASS');
  console.log('All checks passed.');
} finally {
  for (const file of readdirSync(build)) unlinkSync(build + '/' + file);
  rmdirSync(build);
}
