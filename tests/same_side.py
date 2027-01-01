"""What Python says about the rows the page test sends in. Used by tests/same.test.mjs."""

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from hbb.call import call
from hbb.clinvar import ClinVar
from hbb.reference import load

reference = load()
clinvar = ClinVar.read(reference=reference)
answers = []
for name, first, second in json.load(sys.stdin):
    answer = call(reference, clinvar, first, second)
    answers.append([name, answer.label, "|".join(known.short_name for allele in answer.alleles for known in allele.known)])
print(json.dumps(answers))
