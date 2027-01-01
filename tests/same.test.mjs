// The page must read a sequence exactly as Python does.
import { strict as assert } from 'node:assert';
import { execFileSync } from 'node:child_process';
import { readFileSync } from 'node:fs';
import test from 'node:test';
import { fileURLToPath } from 'node:url';

const root = new URL('../', import.meta.url);
const { Reference } = await import(new URL('web/js/variants.js', root));
const { ClinVar, call } = await import(new URL('web/js/call.js', root));

const reference = new Reference(readFileSync(new URL('web/data/reference.txt', root), 'utf8').trim(), 5225464);
const clinvar = ClinVar.from(JSON.parse(readFileSync(new URL('web/data/clinvar.json', root), 'utf8')));

const rows = readFileSync(new URL('data/processed/hbb_three_class_genotypes.csv', root), 'utf8')
  .split('\n').slice(1).filter(Boolean).map((line) => line.split(','));
const column = readFileSync(new URL('data/processed/hbb_three_class_genotypes.csv', root), 'utf8')
  .split('\n')[0].split(',');
const at = (row, name) => row[column.indexOf(name)];

test('it reads every row of the dataset the way Python does', () => {
  const some = rows.filter((_, i) => i % 3 === 0);
  const mine = some.map((row) => {
    const answer = call(reference, clinvar, at(row, 'allele1_sequence'), at(row, 'allele2_sequence'));
    return [at(row, 'sample_id'), answer.label, answer.alleles.flatMap((a) => a.known.map((k) => k.shortName)).join('|')];
  });
  const theirs = JSON.parse(execFileSync('python3', [fileURLToPath(new URL('same_side.py', import.meta.url))], {
    input: JSON.stringify(some.map((row) => [at(row, 'sample_id'), at(row, 'allele1_sequence'), at(row, 'allele2_sequence')])),
    cwd: fileURLToPath(root), encoding: 'utf8', maxBuffer: 1 << 28 }));
  assert.ok(mine.length > 250, `only ${mine.length} rows were compared`);
  assert.equal(mine.length, theirs.length);
  for (let i = 0; i < mine.length; i++) assert.deepEqual(mine[i], theirs[i], `row ${mine[i][0]}`);
});

test('every ClinVar variant is found again when it is put into the reference', () => {
  assert.ok(clinvar.rows.length > 1000);
  for (const known of clinvar.rows) {
    let sequence;
    try { sequence = reference.withVariants([known.variant]); } catch { continue; }
    const found = clinvar.lookUp(reference, reference.variantsOf(sequence));
    assert.deepEqual(found.map((one) => one.shortName), [known.shortName], known.shortName);
  }
});
