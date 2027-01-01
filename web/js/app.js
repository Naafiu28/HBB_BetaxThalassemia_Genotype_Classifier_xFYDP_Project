import { ClinVar, call } from './call.js';
import { Reference, kindOf, named } from './variants.js';

const $ = (selector, root = document) => root.querySelector(selector);
const text = (tag, className, words) => {
  const node = document.createElement(tag);
  if (className) node.className = className;
  if (words !== undefined) node.textContent = words;
  return node;
};

const HERE = location.pathname.includes('/web/') ? '' : '';
const paste = $('#paste');
let reference, clinvar, examples = {}, chosen = null;

// What the page is showing ------------------------------------------------------------

function sequences() {
  const raw = paste.value.trim();
  if (!raw) return null;
  const records = [];
  for (const line of raw.split('\n')) {
    const clean = line.trim();
    if (!clean) continue;
    if (clean.startsWith('>')) records.push({ name: clean.slice(1).trim() || `sequence ${records.length + 1}`, letters: '' });
    else {
      if (!records.length) records.push({ name: 'sequence 1', letters: '' });
      records[records.length - 1].letters += clean.replace(/\s+/g, '').toUpperCase();
    }
  }
  const found = records.filter((one) => one.letters);
  if (!found.length) return null;
  const odd = [...new Set(found.flatMap((one) => [...one.letters]))].filter((letter) => !'ACGTN'.includes(letter));
  if (odd.length) return { problem: `That has letters which are not DNA: ${odd.slice(0, 6).join(' ')}` };
  if (found.length > 2) return { problem: `That has ${found.length} sequences. A person has two copies of the gene, so give one or two.` };
  for (const one of found) {
    if (Math.abs(one.letters.length - reference.letters.length) > 300) {
      return { problem: `“${one.name}” is ${one.letters.length.toLocaleString()} letters. This reads the ${reference.letters.length.toLocaleString()}-letter HBB piece of chromosome 11.` };
    }
  }
  return { records: found.length === 2 ? found : [found[0], { ...found[0], name: `${found[0].name} (same copy again)` }] };
}

function show() {
  const box = $('.verdict'), hits = $('.hits');
  const given = sequences();
  hits.textContent = '';
  $('.ribbons').textContent = '';
  if (!given) {
    box.dataset.label = '';
    $('.label').textContent = 'Nothing to read yet';
    $('.note').textContent = 'Paste the two copies of the gene, or take one of the examples.';
    return;
  }
  if (given.problem) {
    box.dataset.label = '';
    $('.label').textContent = 'That cannot be read';
    $('.note').textContent = given.problem;
    return;
  }
  let answer;
  try {
    answer = call(reference, clinvar, given.records[0].letters, given.records[1].letters);
  } catch (problem) {
    box.dataset.label = '';
    $('.label').textContent = 'That cannot be read';
    $('.note').textContent = `${problem.message}.`;
    return;
  }
  box.dataset.label = answer.label;
  $('.label').textContent = answer.label;
  $('.note').textContent = `${answer.note}.`;

  answer.alleles.forEach((allele, i) => {
    const name = given.records[i].name;
    if (allele.broken.length) {
      hits.append(text('li', 'copy', name));
      for (const known of allele.broken) {
        const row = text('li');
        row.append(text('span', 'what', known.shortName),
          text('span', 'stars', '\u2605'.repeat(known.stars) || '\u00a0'),
          text('span', 'where', `${named(known.variant)} \u00b7 ${kindOf(known.variant)} \u00b7 ClinVar ${known.id}`));
        hits.append(row);
      }
    }
    $('.ribbons').append(ribbon(name, given.records[i].letters, allele));
  });
}

/** One copy of the gene, every letter of it, with the changes marked. */
function ribbon(name, letters, allele) {
  const box = text('div', 'ribbon');
  box.append(text('h3', '', `${name} \u00b7 ${letters.length.toLocaleString()} letters \u00b7 ${allele.changes.length || 'no'} change${allele.changes.length === 1 ? '' : 's'}`));
  const strip = text('p', 'letters');
  const verdicts = new Map();
  for (const known of allele.known) {
    for (let p = known.variant.at; p < known.variant.at + known.variant.was.length; p++) verdicts.set(p, known.verdict);
  }
  for (const change of allele.changes) {
    for (let p = change.at; p < change.at + change.was.length; p++) if (!verdicts.has(p)) verdicts.set(p, 'none');
  }
  // The sequence is walked against the reference so an added or lost letter keeps the marks lined up
  let at = reference.start, shown = '';
  const flush = () => { if (shown) { strip.append(shown); shown = ''; } };
  const sorted = [...allele.changes].sort((a, b) => a.at - b.at);
  let read = 0;
  for (const change of sorted) {
    const skip = change.at - at;
    shown += letters.slice(read, read + skip);
    read += skip;
    at = change.at;
    flush();
    const mark = text('b', verdicts.get(change.at) || 'none', letters.slice(read, read + change.now.length));
    mark.title = `${named(change)} \u00b7 ${verdicts.get(change.at) === 'pathogenic' ? 'causes beta-thalassemia' : verdicts.get(change.at) === 'benign' ? 'harmless' : 'no verdict in ClinVar'}`;
    strip.append(mark);
    read += change.now.length;
    at += change.was.length;
  }
  shown += letters.slice(read);
  flush();
  box.append(strip);
  return box;
}

// The pieces that only need the numbers -------------------------------------------------

function legend() {
  const list = $('.legend');
  for (const [name, words] of [['pathogenic', 'ClinVar calls this change a cause of beta-thalassemia'],
    ['benign', 'ClinVar calls it harmless. Most people carry a few'],
    ['none', 'ClinVar has no verdict on it']]) {
    const row = text('div');
    row.append(text('dt', name, 'ACGT'), text('dd', '', words));
    list.append(row);
  }
}

function chart(report) {
  const rows = [['Reading and looking up', report.lookup.test_rows.macro_f1, true],
    ...Object.entries(report.models).map(([name, row]) => [name, row.test.macro_f1, false])];
  rows.sort((a, b) => b[1] - a[1]);
  for (const [name, value, best] of rows) {
    const bar = text('div', `bar${best ? ' best' : ''}`);
    bar.append(text('span', '', name), text('span', '', value.toFixed(2)));
    const track = text('span', 'track');
    const fill = text('i');
    fill.style.width = `${value * 100}%`;
    track.append(fill);
    bar.append(track);
    $('.bars').append(bar);
  }
}

/** The same insertion written in each place it could go. A real run of letters in this gene. */
function shifter() {
  const runStart = 5225482, runLength = 6, wings = 3;
  const run = reference.letters.slice(runStart - reference.start, runStart - reference.start + runLength);
  const before = reference.letters.slice(runStart - reference.start - wings, runStart - reference.start);
  const after = reference.letters.slice(runStart - reference.start + runLength, runStart - reference.start + runLength + wings);
  const slider = $('#shift');
  slider.max = String(runLength);
  slider.value = String(runLength);
  const draw = () => {
    const where = Number(slider.value);
    const strip = $('.strip');
    strip.textContent = '';
    strip.append(before + run.slice(0, where), text('b', '', run[0]), run.slice(where) + after);
    const at = runStart - 1 + where;
    const anchor = reference.at(at);
    $('.written').textContent = `${at}:${anchor}>${anchor}${run[0]}  ·  an extra ${run[0]} after position ${at.toLocaleString()}`;
    $('.found').textContent = where === 0
      ? 'As far left as it will go. This is the one everybody agrees on, and the one ClinVar has.'
      : `The same gene either way: ${before}${run}${run[0]}${after}. Only the writing differs, and a lookup that compares the writing finds nothing.`;
  };
  slider.addEventListener('input', draw);
  draw();
}

// Setting up ----------------------------------------------------------------------------

function exampleButtons() {
  const box = $('.buttons');
  for (const [name, letters] of Object.entries(examples)) {
    const button = text('button', '', name);
    button.type = 'button';
    button.onclick = () => {
      chosen = chosen === name ? null : name;
      paste.value = chosen ? letters : '';
      for (const other of box.children) other.setAttribute('aria-pressed', other.textContent === chosen);
      show();
    };
    button.setAttribute('aria-pressed', 'false');
    box.append(button);
  }
}

paste.addEventListener('input', () => {
  chosen = null;
  for (const button of $('.buttons').children) button.setAttribute('aria-pressed', 'false');
  show();
});

Promise.all(['data/reference.txt', 'data/clinvar.json', 'data/examples.json', 'results.json']
  .map((name) => fetch(HERE + name).then((answer) => (name.endsWith('.json') ? answer.json() : answer.text()))))
  .then(([letters, known, given, report]) => {
    reference = new Reference(letters.trim(), 5225464);
    clinvar = ClinVar.from(known);
    examples = given.examples;
    exampleButtons();
    legend();
    chart(report);
    shifter();
    $('.counts').textContent = `It has a verdict on ${clinvar.rows.filter((one) => one.verdict === 'pathogenic').length} changes in this gene that cause beta-thalassemia and ${clinvar.rows.filter((one) => one.verdict === 'benign').length} it calls harmless.`;
    show();
    document.documentElement.dataset.ready = '';
  })
  .catch((problem) => {
    $('.label').textContent = 'The reader did not load';
    $('.note').textContent = `${problem.message}. Check your connection and load the page again.`;
  });
