"""Small human reference catalogue and conservative metadata identification.

No genome downloads or network calls. Provider URLs identify the requested
resource, not the contents of an already downloaded sequence file.
"""

import re
from pathlib import Path
from urllib.parse import urlsplit
from recombination.core.path_utils import display_path, to_relative, contained_path


HUMAN = "Homo sapiens"
ASSEMBLIES = {
    "hs1": {"label": "hs1 — T2T-CHM13v2.0",
            "genome": "https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/hs1.fa.gz",
            "chromosome_sizes": "https://hgdownload.soe.ucsc.edu/goldenPath/hs1/bigZips/hs1.chrom.sizes.txt",
            "cytobands": "https://api.genome.ucsc.edu/getData/track?genome=hs1&track=cytoBandIdeo"},
    "hg38": {"label": "hg38 — GRCh38",
             "genome": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz",
             "chromosome_sizes": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.chrom.sizes",
             "cytobands": "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBandIdeo.txt.gz"},
}
ACCESSIONS = {"GCA_009914755.4": "hs1", "GCF_009914755.1": "hs1",
              "GCA_000001405.15": "hg38", "GCA_000001405.29": "hg38",
              "GCF_000001405.40": "hg38"}


def canonical_assembly(value):
    value = value.strip()
    aliases = {"hs1": "hs1", "t2t-chm13v2.0": "hs1", "chm13v2.0": "hs1",
               "hg38": "hg38", "grch38": "hg38", "grch38.p14": "hg38"}
    return ACCESSIONS.get(value.upper(), aliases.get(value.casefold(), value))


def is_human(value):
    return value.strip().casefold() == HUMAN.casefold()


def suggestions(species, assembly):
    return ASSEMBLIES.get(canonical_assembly(assembly)) if is_human(species) else None


def url_identity(location):
    """Only recognise provider-controlled hosts and structured resource paths."""
    parsed = urlsplit(location)
    host = (parsed.hostname or "").lower()
    assembly = None
    if host in {"hgdownload.soe.ucsc.edu", "hgdownload.cse.ucsc.edu", "hgdownload.ucsc.edu",
                "hgdownload.gi.ucsc.edu"}:
        match = re.match(r"/goldenPath/(hs1|hg38)/", parsed.path)
        if match:
            assembly = match.group(1)
    elif host in {"ftp.ncbi.nlm.nih.gov", "datasets.ncbi.nlm.nih.gov"}:
        for accession, known in ACCESSIONS.items():
            if re.search(re.escape(accession) + r"(?:_|/|$)", parsed.path):
                assembly = known
                break
    if assembly:
        return {"species": HUMAN, "assembly": assembly,
                "evidence": "Provider resource URL: " + location}
    return {}


def identify_reference(source, config_path):
    """Use a provider URL or a single adjacent assembly report, never a basename."""
    if source["kind"] == "url":
        return url_identity(source["location"])
    if isinstance(source["location"], dict):
        # A cache reference is provenance, not fresh biological evidence.
        return {}
    path = Path(source["location"]).expanduser()
    if not path.is_absolute():
        path = Path(config_path).resolve().parent / path
    folder = path if path.is_dir() else path.parent
    reports = sorted(folder.glob("*assembly_report.txt")) if folder.is_dir() else []
    if len(reports) != 1:
        return {}
    try:
        contained_path(to_relative(reports[0], Path(config_path).resolve().parent), Path(config_path).resolve().parent)
    except ValueError:
        return {}
    # Assembly reports are small. Avoid reading arbitrary large local files.
    if reports[0].stat().st_size > 1_000_000:
        return {}
    fields = {}
    with reports[0].open(encoding="utf-8-sig") as handle:
        for line in handle:
            match = re.match(r"#\s*(Organism name|Assembly name|GenBank assembly accession|RefSeq assembly accession):\s*(.+)", line)
            if match:
                fields[match.group(1)] = match.group(2).strip()
    species = re.sub(r"\s*\([^)]*\)\s*$", "", fields.get("Organism name", ""))
    assembly = fields.get("GenBank assembly accession") or fields.get("RefSeq assembly accession") or fields.get("Assembly name")
    result = {"evidence": "Adjacent assembly report (sequence linkage pending): " + display_path(reports[0], Path(config_path).resolve().parent)}
    if species:
        result["species"] = species
    if assembly:
        result["assembly"] = canonical_assembly(assembly)
    return result if species or assembly else {}
