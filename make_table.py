#!/usr/bin/env python3
"""table_all_cases.md: printed Hirshfeld charges of every run against the independent reference (reference.json).
usage: make_table.py <label of a build> [<label> ...]"""
import glob
import json
import os
import re
import sys

TOLERANCE = 0.02  # e, allowed difference between a printed charge and the reference


def printed_charges(name):
    """net charges and spin moments of one output, or a reason why there are none"""
    if not os.path.exists(name):
        return "not run", None
    text = open(name, errors="replace").read()
    if "Hirshfeld Charges" not in text:
        found = re.search(r"\[ABORT\]\s*\*\s*\*\s*\\___/\s*(.*?)\s*\*", text)
        return "no charges: " + (found.group(1) if found else "run ended early"), None
    rows = text[text.index("Hirshfeld Charges"):].split("\n")[3:]
    charges, spins = [], []
    for row in rows:
        words = row.split()
        if len(words) < 6:
            break
        if "NaN" in row or "*" in row:
            return "NaN or overflow", None
        charges.append(float(words[-1]))
        spins.append(float(words[-2]))
    return charges, spins


if __name__ == "__main__":
    labels = sys.argv[1:]
    lines = ["| system | method | charges | atoms | reference | " + " | ".join(f"{l}, {n} rank{'s' * (n > 1)}" for l in labels for n in (1, 2)) + " | largest error | right |",
             "|" + "---|" * (6 + 2 * len(labels) + 1)]
    count = {}
    for path in sorted(glob.glob("cases/*/*/")):
        _, system, method = path.strip("/").split("/")
        if not os.path.exists(path + "reference.json"):
            lines.append(f"| {system} | {method} | no reference |")
            continue
        reference = json.load(open(path + "reference.json"))
        atoms = reference["atoms"]
        distinct = [i for i, a in enumerate(atoms) if a not in atoms[:i]] if system != "formamide" else range(len(atoms))
        for shape, key in (("DENSITY", "free_atom"), ("GAUSSIAN", "gaussian_number")):
            for charge in ("ATOMIC", "MULLIKEN"):
                for step in ("one_step", "iterated"):
                    ref = reference[f"{key}_iterated" if step == "iterated" else f"{key}_{charge}_{step}"]
                    cells, errors = [], []
                    for label in labels:
                        worst = 0.0
                        for ranks in (1, 2):
                            q, spin = printed_charges(f"{path}{label}_{ranks}_ranks/{shape}_{charge}_{step}.out")
                            if isinstance(q, str):
                                cells.append(q)
                                worst = float("inf")
                                continue
                            worst = max([worst] + [abs(a - b) for a, b in zip(q, ref["charges"])] + [abs(x) for x in q[len(atoms):]])
                            text = " ".join(f"{q[i]:.3f}" for i in distinct)
                            if "spin_moments" in ref:
                                worst = max([worst] + [abs(a - b) for a, b in zip(spin, ref["spin_moments"])])
                                text += " (spin " + " ".join(f"{spin[i]:.3f}" for i in distinct) + ")"
                            cells.append(text)
                        errors.append(worst)
                        good, total = count.get((label, method, shape, step), (0, 0))
                        count[label, method, shape, step] = (good + (worst < TOLERANCE), total + 1)
                    text = " ".join(f"{ref['charges'][i]:.3f}" for i in distinct)
                    if "spin_moments" in ref:
                        text += " (spin " + " ".join(f"{ref['spin_moments'][i]:.3f}" for i in distinct) + ")"
                    lines.append(f"| {system} | {method} | {shape} {charge} {step.replace('_', ' ')} | {' '.join(atoms[i] for i in distinct)} | {text} | " +
                                 " | ".join(cells) + " | " + " / ".join(f"{e:.3f}" for e in errors) + " | " + " / ".join("yes" if e < TOLERANCE else "NO" for e in errors) + " |")
    with open("table_all_cases.md", "w") as f:
        f.write("\n".join(lines) + "\n")
    print(f"cases with all charges (and spin moments) within {TOLERANCE} e of the reference, 1 and 2 ranks")
    for (label, method, shape, step), (good, total) in sorted(count.items()):
        print(f"{label:16s} {method:18s} {shape:9s} {step:9s} {good:3d} of {total}")
