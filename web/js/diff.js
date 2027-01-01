// The same as hbb/diff.py. Myers' algorithm: it walks through the number of differences,
// so it is quick when there are few, which is the case for two versions of one gene.

export const MAX_DIFFERENCES = 400;

/** Every difference between two sequences, left to right. Letters lost and letters gained
 * in the same place are one change, not two. */
export function changes(before, now) {
  const found = [];
  let i = 0, j = 0, taken = '', added = '';
  for (const [what, n] of steps(before, now)) {
    if (what === '=') {
      if (taken || added) {
        found.push({ start: i - taken.length, startNow: j - added.length, was: taken, now: added });
        taken = added = '';
      }
      i += n;
      j += n;
    } else if (what === '-') {
      taken += before.slice(i, i + n);
      i += n;
    } else {
      added += now.slice(j, j + n);
      j += n;
    }
  }
  if (taken || added) found.push({ start: i - taken.length, startNow: j - added.length, was: taken, now: added });
  return found;
}

function steps(before, now) {
  if (!before || !now) return [['-', before.length], ['+', now.length]].filter(([, n]) => n);
  const n = before.length, m = now.length;
  const furthest = new Map([[1, 0]]);
  const history = [];
  const limit = Math.min(MAX_DIFFERENCES, n + m);
  for (let d = 0; d <= limit; d++) {
    history.push(new Map(furthest));
    for (let k = -d; k <= d; k += 2) {
      const down = k === -d || (k !== d && (furthest.get(k - 1) ?? -1) < (furthest.get(k + 1) ?? -1));
      let x = down ? (furthest.get(k + 1) ?? 0) : (furthest.get(k - 1) ?? 0) + 1;
      let y = x - k;
      while (x < n && y < m && before[x] === now[y]) { x++; y++; }
      furthest.set(k, x);
      if (x >= n && y >= m) return walkBack(history, k, d, before);
    }
  }
  throw new Error(`These two sequences differ in more than ${MAX_DIFFERENCES} places; they are probably not the same gene`);
}

function walkBack(history, k, d, before) {
  const found = [];
  let x = before.length;
  for (let step = d; step > 0; step--) {
    const was = history[step];
    const down = k === -step || (k !== step && (was.get(k - 1) ?? -1) < (was.get(k + 1) ?? -1));
    const cameFrom = down ? k + 1 : k - 1;
    const startX = was.get(cameFrom) ?? 0;
    const middleX = down ? startX : startX + 1;
    if (x > middleX) found.push(['=', x - middleX]);
    found.push(down ? ['+', 1] : ['-', 1]);
    x = startX;
    k = cameFrom;
  }
  if (x) found.push(['=', x]);
  found.reverse();
  const joined = [];
  for (const [what, n] of found) {
    if (joined.length && joined[joined.length - 1][0] === what) joined[joined.length - 1][1] += n;
    else joined.push([what, n]);
  }
  return joined;
}
