#!/usr/bin/env python

import sys
import csv
from collections import defaultdict

from dark.utils import pct

from fcs_analysis import VALINE_OFFSET


def main():
    reader = csv.reader(sys.stdin, delimiter="\t")
    counts = defaultdict(int)
    valine_counts = defaultdict(int)

    assert next(reader) == ["NT", "AA", "Country", "Date"]

    for count, (_, aa, country, _) in enumerate(reader, start=1):
        counts[country] += 1
        if aa[VALINE_OFFSET] == "V":
            valine_counts[country] += 1

    fractions = []

    for country, valine_count in sorted(valine_counts.items()):
        fractions.append((valine_count, counts[country], country))

    def key(x):
        _, count, country = x
        return (count, country)

    fractions.sort(key=key, reverse=True)

    for valine_count, count, country in fractions:
        if count > 1000:
            print(f"{country} {pct(valine_count, counts[country])}")


if __name__ == "__main__":
    main()
