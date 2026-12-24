"""Scale selected pond densities, fill absent taxa, and center across ponds."""

import csv
from collections import defaultdict
from pathlib import Path
from statistics import mean


DATA_DIR = Path(__file__).resolve().parent / "Dataset" / "piscines"
SOURCE = DATA_DIR / "TableAbundance_filtered_cooccurrence_selected.txt"
OUTPUT = SOURCE.with_name(SOURCE.stem + "_centered.txt")
DENSITY = "totDensity_nr_m3"


def preprocess(rows):
    """Yield a complete taxon-by-pond grid for each sampling date and group."""
    ponds = defaultdict(set)
    taxa = defaultdict(set)
    observations = defaultdict(dict)
    for row in rows:
        date, group = row["date"], row["samplingType"]
        pond, taxon = int(row["lakeNr"]), row["taxon"]
        ponds[date].add(pond)
        taxa[date, group].add(taxon)
        value = row[DENSITY].strip()
        if value in {"", "NA", "NaN"}:
            continue
        sample = observations[date, group, pond]
        if taxon in sample:
            raise ValueError(f"Duplicate density for {date}, {group}, {pond}, {taxon}")
        sample[taxon] = float(value)

    for (date, group), species in sorted(taxa.items()):
        sites = sorted(ponds[date])
        scaled = {}
        for pond in sites:
            sample = observations[date, group, pond]
            if not sample:
                continue
            low, high = min(sample.values()), max(sample.values())
            for taxon, value in sample.items():
                scaled[taxon, pond] = (value - low) / (high - low) if high > low else 0.0

        for taxon in sorted(species):
            densities = [scaled.get((taxon, pond), 0.0) for pond in sites]
            average = mean(densities)
            for pond, value in zip(sites, densities):
                yield date, group, taxon, pond, value - average


def main():
    with SOURCE.open(newline="", encoding="utf-8") as stream:
        result = list(preprocess(csv.DictReader(stream, delimiter="\t")))
    with OUTPUT.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["date", "samplingType", "taxon", "lakeNr", DENSITY])
        writer.writerows(result)
    print(f"Saved {len(result)} centered densities to {OUTPUT}")


if __name__ == "__main__":
    main()
