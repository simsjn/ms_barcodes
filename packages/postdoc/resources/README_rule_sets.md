# rule_sets.csv

Barcode composition rules, one column group per rule set, read by
`postdoc.flycodes.design.rule_set_to_options` with `pd.read_csv(RULE_SETS, header=[0, 1])`.
The two header rows and the leading index column are part of that contract; do not reformat them.

**The two rule sets the paper used:**

| Rule set | Interior alphabet | Terminal residue | Library |
| --- | --- | --- | --- |
| `run101_noDE_termK` | ADEGILNPQSTVY | K | N-terminal v2, 74,941 barcodes (isoleucine permitted) |
| `run103_JS_rules_termR` | ADEGLNPQSTVY | R | C-terminal, 63,191 cloned (isoleucine excluded) |

Checked on 30 Dec 2026 by parsing this file the way `rule_set_to_options` does and testing every
published barcode against it: 0 violations in all 74,941 N-terminal and all 63,191 C-terminal
barcodes.

## Why this file is committed, and why not to regenerate it

It used to be produced from a private Google Sheet by `update_resources()` and excluded by
`.gitignore`, so a fresh clone had no rules at all and `rule_set_to_options` raised on every run.
It is committed for that reason, and because the published libraries cannot be reproduced without
it.

The Drive sheet is private, is not versioned with the code, and has already drifted from these
rules: it once gave `run101_noDE_termK` the 9-residue interior alphabet AGINPQSTV, which does not
produce the published N-terminal set. `update_resources()` therefore refuses to overwrite this
file unless called with `force=True`. If you do force it, diff the result before committing - a
silent change here changes which barcodes the pipeline designs, with nothing else to show for it.
