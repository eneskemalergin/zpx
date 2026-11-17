"""Cleavage sites of the rules Pyteomics and OpenMS publish as regular expressions.

usage: rules.py SELECTORS SEQUENCES [ENZYMES_XML]

SELECTORS holds one rule per line, `expasy|psims|openms TAB NAME`: a key of Pyteomics'
`parser.expasy_rules` or `parser.psims_rules`, or the Name of an enzyme in OpenMS's Enzymes.xml,
whose path is the third argument. SEQUENCES holds one sequence per line.

For each rule, in order, it writes `rule TAB SOURCE TAB NAME TAB EXPRESSION`, then for each
sequence `sites TAB SOURCE TAB NAME TAB INDEX TAB SITES`: the ends of the expression's matches
inside the sequence, in order, joined by commas. Python's `re` evaluates every expression, as
Pyteomics does. OpenMS's `no cleavage` entry never cuts.
"""

import re
import sys
import xml.etree.ElementTree as ET

from pyteomics import parser


def main():
    if len(sys.argv) not in (3, 4):
        sys.exit(__doc__.split("\n\n")[1])
    with open(sys.argv[2]) as handle:
        sequences = handle.read().split("\n")[:-1]
    tables = {"expasy": parser.expasy_rules, "psims": parser.psims_rules, "openms": {}}
    if len(sys.argv) == 4:
        for node in ET.parse(sys.argv[3]).iter("NODE"):
            fields = {item.attrib["name"]: item.attrib["value"] for item in node.findall("ITEM")}
            if "Name" in fields and "RegEx" in fields:
                tables["openms"][fields["Name"]] = fields["RegEx"]
    out = sys.stdout
    with open(sys.argv[1]) as handle:
        for line in handle.read().splitlines():
            source, name = line.split("\t")
            expression = tables[source][name]
            out.write(f"rule\t{source}\t{name}\t{expression}\n")
            never = source == "openms" and name == "no cleavage"
            compiled = re.compile("(?!)" if never else expression)
            for index, sequence in enumerate(sequences):
                ends = sorted({m.end() for m in compiled.finditer(sequence) if 0 < m.end() < len(sequence)})
                out.write(f"sites\t{source}\t{name}\t{index}\t{','.join(map(str, ends))}\n")


if __name__ == "__main__":
    main()
