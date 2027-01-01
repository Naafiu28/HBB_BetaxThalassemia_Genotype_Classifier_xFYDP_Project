// The same as hbb/clinvar.py and hbb/call.py.
import { named } from './variants.js';

export const LABELS = ['Normal', 'Carrier', 'Affected'];

export class ClinVar {
  constructor(rows) {
    this.rows = rows;
    this.byVariant = new Map(rows.map((row) => [named(row.variant), row]));
  }

  static from(data) {
    return new ClinVar(data.rows.map(([at, was, now, pathogenic, shortName, id, stars]) => ({
      variant: { at, was, now }, verdict: pathogenic ? 'pathogenic' : 'benign', shortName, id, stars })));
  }

  get(variant) { return this.byVariant.get(named(variant)); }

  /** What ClinVar says about these changes. Some entries cover two or three neighbouring
   * letters at once, so runs that sit close together are also tried as one. */
  lookUp(reference, variants, join = 6) {
    const found = [];
    let i = 0;
    while (i < variants.length) {
      let joined = false;
      for (const size of [3, 2]) {
        const run = variants.slice(i, i + size);
        if (run.length === size && run[size - 1].at - run[0].at <= join) {
          const known = this.get(reference.merged(run));
          if (known) { found.push(known); i += size; joined = true; break; }
        }
      }
      if (joined) continue;
      const known = this.get(variants[i]);
      if (known) found.push(known);
      i++;
    }
    return found;
  }
}

export function call(reference, clinvar, first, second) {
  const alleles = [first, second].map((sequence) => {
    const changes = reference.variantsOf(sequence);
    const known = clinvar.lookUp(reference, changes);
    const spokenFor = new Set();
    for (const one of known) {
      for (let p = one.variant.at; p < one.variant.at + one.variant.was.length; p++) spokenFor.add(p);
    }
    return { changes, known, broken: known.filter((one) => one.verdict === 'pathogenic'),
             unknown: changes.filter((change) => !spokenFor.has(change.at)) };
  });
  const broken = alleles.filter((allele) => allele.broken.length).length;
  const unknown = alleles.reduce((n, allele) => n + allele.unknown.length, 0);
  let note;
  if (broken === 0) {
    note = 'No change known to cause beta-thalassemia'
      + (unknown ? `, but ${unknown} change${unknown > 1 ? 's' : ''} ClinVar has no verdict on` : '');
  } else if (broken === 1) {
    note = 'One copy carries a change known to cause beta-thalassemia; the other looks healthy';
  } else {
    note = 'Both copies carry a change known to cause beta-thalassemia';
  }
  return { alleles, label: LABELS[broken], note, brokenCopies: broken };
}
