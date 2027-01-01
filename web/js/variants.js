// The same as hbb/variants.py. One way of writing a change, so that two people mean the same.
import { changes } from './diff.js';

export const named = ({ at, was, now }) => `${at}:${was}>${now}`;
export const kindOf = ({ was, now }) => (was.length === now.length
  ? (was.length === 1 ? 'swap' : 'swap of several letters')
  : (now.length > was.length ? 'insertion' : 'deletion'));

const sharedStart = (a, b) => { let n = 0; while (n < Math.min(a.length, b.length) && a[n] === b[n]) n++; return n; };
const sharedEnd = (a, b) => sharedStart([...a].reverse().join(''), [...b].reverse().join(''));

export class Reference {
  constructor(letters, start) {
    this.letters = letters.toUpperCase();
    this.start = start;
  }

  get end() { return this.start + this.letters.length - 1; }

  at(position) { return this.letters[position - this.start]; }

  /** Writes one change the way a VCF file would. */
  normalised(at, was, now) {
    was = was.toUpperCase();
    now = now.toUpperCase();
    while (was && now && was[was.length - 1] === now[now.length - 1]) { was = was.slice(0, -1); now = now.slice(0, -1); }
    while (was && now && was[0] === now[0]) { at++; was = was.slice(1); now = now.slice(1); }
    if (was && now) return { at, was, now };

    let letters = was || now;
    while (at > this.start + 1 && letters && this.at(at - 1) === letters[letters.length - 1]) {
      at--;
      letters = letters[letters.length - 1] + letters.slice(0, -1);
    }
    if (was) was = letters; else now = letters;
    const anchor = this.at(at - 1);
    return { at: at - 1, was: anchor + was, now: anchor + now };
  }

  /** Every change between this reference and a sequence, each written the agreed way. */
  variantsOf(sequence, joinWithin = 12) {
    sequence = sequence.toUpperCase();
    const pieces = [];
    for (const change of changes(this.letters, sequence)) {
      const here = [change.start, change.start + change.was.length, change.startNow, change.startNow + change.now.length];
      if (pieces.length && here[0] - pieces[pieces.length - 1][1] <= joinWithin) {
        const before = pieces[pieces.length - 1];
        pieces[pieces.length - 1] = [before[0], here[1], before[2], here[3]];
      } else pieces.push(here);
    }
    return pieces.flatMap(([first, last, firstNow, lastNow]) =>
      this.read(this.start + first, this.letters.slice(first, last), sequence.slice(firstNow, lastNow)));
  }

  read(at, was, now) {
    if (was.length === now.length) {
      return [...was].map((letter, i) => [letter, now[i], i]).filter(([a, b]) => a !== b)
        .map(([a, b, i]) => this.normalised(at + i, a, b));
    }
    const found = [];
    while (was.length > 1 && now.length > 1 && was[0] !== now[0] && sharedStart(was.slice(1), now.slice(1)) >= 3) {
      found.push(this.normalised(at, was[0], now[0]));
      at++; was = was.slice(1); now = now.slice(1);
    }
    while (was.length > 1 && now.length > 1 && was[was.length - 1] !== now[now.length - 1]
           && sharedEnd(was.slice(0, -1), now.slice(0, -1)) >= 3) {
      found.push(this.normalised(at + was.length - 1, was[was.length - 1], now[now.length - 1]));
      was = was.slice(0, -1); now = now.slice(0, -1);
    }
    found.push(this.normalised(at, was, now));
    return found.sort((a, b) => a.at - b.at || a.was.localeCompare(b.was) || a.now.localeCompare(b.now));
  }

  /** Several changes close together, written as one. */
  merged(variants) {
    const first = Math.min(...variants.map((one) => one.at));
    const last = Math.max(...variants.map((one) => one.at + one.was.length));
    const was = this.letters.slice(first - this.start, last - this.start);
    let now = was;
    for (const one of [...variants].sort((a, b) => b.at - a.at)) {
      const cut = one.at - first;
      now = now.slice(0, cut) + one.now + now.slice(cut + one.was.length);
    }
    return this.normalised(first, was, now);
  }

  withVariants(variants) {
    let letters = this.letters;
    for (const one of [...variants].sort((a, b) => b.at - a.at)) {
      const cut = one.at - this.start;
      if (letters.slice(cut, cut + one.was.length) !== one.was) throw new Error(`${named(one)} does not match the reference`);
      letters = letters.slice(0, cut) + one.now + letters.slice(cut + one.was.length);
    }
    return letters;
  }
}
