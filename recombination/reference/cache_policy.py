"""Versioned per-artifact eligibility. Custom sources are never promoted."""

import gzip
import hashlib
from pathlib import Path

from recombination.core.shared_cache import reference
from recombination.reference.reference_sources import ASSEMBLIES, canonical_assembly, is_human

PROFILE_VERSION = "human-defaults-v1"
DEMO_FASTA = b">1 synthetic-only\nACGTacgtNN\n>chr02 synthetic-only\nATATATRY\n>MT synthetic-only\nACGT\n"
DEMO_BANDS = b"chr1\t0\t5\tp1\tgneg\nchr1\t5\t10\tq1\tacen\nchr2\t0\t8\tp1\tacen\n"


def profile(config, root):
    from recombination.reference.reference_preparation import original_asset
    from recombination.core.artifact_refs import resolve_location
    if config.get("cache", {}).get("mode", "default_only") == "off" or not is_human(config["reference"]["species"]):
        return None
    if any(v.get("status") == "user_override" for v in config["reference"].get("verification", {}).values()):
        return None
    source = original_asset(config, "source")
    assembly = canonical_assembly(config["reference"]["assembly"])
    if assembly in ASSEMBLIES and source == {"kind": "url", "location": ASSEMBLIES[assembly]["genome"]}:
        return {"id": PROFILE_VERSION + ":" + assembly, "assembly": assembly}
    # Explicit, byte-checked synthetic profile, never confused with human data.
    if assembly == "synthetic-M3" and source["kind"] == "fasta":
        try:
            path = resolve_location(source["location"], root)
            if path.stat().st_size <= 4096:
                with gzip.open(path, "rb") as handle:
                    if handle.read(4097) == DEMO_FASTA:
                        return {"id": "synthetic-demo-v1", "assembly": assembly}
        except (OSError, ValueError, EOFError):
            pass
    return None


def standard_asset(config, root, asset):
    from recombination.reference.reference_preparation import original_asset
    from recombination.core.artifact_refs import resolve_location
    selected = profile(config, root)
    if selected is None:
        return None
    value = original_asset(config, asset)
    if asset == "source":
        return selected
    if selected["assembly"] in ASSEMBLIES:
        return selected if value == {"kind": "url", "location": ASSEMBLIES[selected["assembly"]][asset]} else None
    if asset == "chromosome_sizes" and value["kind"] == "calculate":
        return selected
    if asset == "cytobands" and value["kind"] == "local":
        try:
            path = resolve_location(value["location"], root)
            if path.stat().st_size <= 2 * len(DEMO_BANDS) and path.read_text(encoding="utf-8").encode() == DEMO_BANDS:
                return selected
        except (OSError, ValueError):
            pass
    return None


def chromosomes_default(config, selected):
    from recombination.config.run_config import CHROMOSOMES
    from recombination.reference.reference_io import canonical_name
    expected = ["chr1", "chr2", "chrM"] if selected["assembly"] == "synthetic-M3" else CHROMOSOMES
    return [canonical_name(c, config["reference"]["species"]) for c in config["chromosomes"]] == expected


def stage_policy(stage_id, config, root):
    # New scientific adapters must declare their own relevant defaults first.
    if stage_id not in ("S01", "S02", "S03", "S04", "S05"):
        return None
    selected = profile(config, root)
    if selected is None:
        return None
    if stage_id == "S01":
        return {"profile": selected["id"], "source": ASSEMBLIES[selected["assembly"]]["genome"]
                if selected["assembly"] in ASSEMBLIES else "synthetic-demo-canonical-v1"}
    if not chromosomes_default(config, selected):
        return None
    if stage_id in ("S04", "S05"):
        from recombination.config.run_config import MOTIFS, validate_motifs
        if validate_motifs(config["motifs"]) != MOTIFS:
            return None
    if stage_id == "S03" and any(standard_asset(config, root, asset) is None for asset in ("chromosome_sizes", "cytobands")):
        return None
    from recombination.reference.reference_io import canonical_name
    result = {"profile": selected["id"], "chromosomes": [canonical_name(c, config["reference"]["species"]) for c in config["chromosomes"]]}
    if stage_id in ("S04", "S05"):
        from recombination.analysis.d3u_pipeline import settings
        result.update(settings(config))
    return result


def source_recipe(context, config, asset, *, checksum=None):
    selected = standard_asset(config, context.runner.root, asset)
    if selected is None:
        return False
    # Downloaded bytes depend on source/version, not on run or rendering code.
    return {"role": "reference-source", "profile": selected["id"], "asset": asset,
            "contract": "download-v1", "provider_md5": checksum,
            "source": ASSEMBLIES[selected["assembly"]]["genome" if asset == "source" else asset]
                      if selected["assembly"] in ASSEMBLIES else "synthetic-demo-canonical-v1"}


def method_fingerprint(stage):
    """Relevant adapter/parser code identity, independent of docs and Git commits."""
    import inspect
    from recombination.core.pipeline_runner import digest
    source = Path(inspect.getfile(stage.handler)).read_bytes() if stage.handler else b""
    io_path = Path(__file__).with_name("reference_io.py")
    return digest({"method": stage.version, "handler_module": hashlib.sha256(source).hexdigest(),
                   "policy": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                   "reference_io": hashlib.sha256(io_path.read_bytes()).hexdigest()})
