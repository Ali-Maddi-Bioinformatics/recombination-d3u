"""Guided setup with conditional worker questions; no genome processing."""

import math
from recombination.core.artifact_refs import display_location
from pathlib import Path
from textwrap import dedent

from recombination.reference.reference_sources import (HUMAN, ASSEMBLIES, canonical_assembly, is_human,
                               suggestions, identify_reference)
from recombination.config.run_config import (CHROMOSOMES, MOTIFS, ConfigError, resolve_path,
                        validate_config, validate_url, validation_notes, validate_motifs,
                        execution_settings, PARALLEL_STAGES)
from recombination.core.path_utils import require_relative
from recombination.cli import console_ui as ui
from recombination.reference.genome_inputs import discover_genomes, plan_reuse


def section(title, role="section"):
    ui.section(title, role)


def body(text):
    print(dedent(text).strip("\n"))


def text_input(title, explanation, input_fn, *, default=None, label=None, example=None):
    ui.question(title)
    body(explanation)
    if example:
        print("\n    Example: " + example)
    print("\n" + ui.styled("    Default: " + (label if label else str(default) if default not in (None, "") else "None — required"), "default"))
    while True:
        value = ui.read_input("\n    Your input: ", input_fn).strip()
        if not value:
            if default is None:
                ui.error("This field is required and has no default. Please enter a value.")
                continue
            value = default
        return value


def choice(title, explanation, options, input_fn, default=1):
    ui.question(title)
    body(explanation)
    print()
    for index, option in enumerate(options, 1):
        lines = option.splitlines()
        print("    [%d] %s" % (index, lines[0]))
        for line in lines[1:]:
            print("        " + line)
        print()
    print(ui.styled("    Default: " + ("[%d] %s" % (default, options[default - 1].splitlines()[0])
                              if default else "None — required"), "default"))
    while True:
        answer = ui.read_input("\n    Your choice: ", input_fn).strip()
        if not answer and default:
            return default
        if answer.isascii() and answer.isdigit() and 1 <= int(answer) <= len(options):
            return int(answer)
        ui.error("Please choose one of: %s." % ", ".join(str(i) for i in range(1, len(options) + 1)))


def custom_number(title, explanation, default, label, input_fn, *, minimum=0, fraction=False):
    custom_labels = {"Genomic bin size": "Enter another bin size",
                     "Local background radius": "Enter another radius",
                     "Terminal-region radius": "Enter another radius",
                     "Pericentromeric-region radius": "Enter another radius",
                     "Statistical significance threshold": "Enter another threshold",
                     "Figure resolution": "Enter another resolution"}
    selected = choice(title, explanation, [label, custom_labels.get(title.split(". ", 1)[-1], "Enter another value")], input_fn)
    if selected == 1:
        return default
    while True:
        raw = text_input(title.split(". ", 1)[-1] + " — custom value", "    " + ("Enter a decimal number greater than 0 and less than 1." if fraction else
            "Enter a whole number in base pairs, without commas. Zero is allowed." if minimum == 0 else
            "Enter a positive whole number, without commas."), input_fn, example=str(default))
        try:
            value = float(raw) if fraction else int(raw)
            if fraction:
                if not math.isfinite(value) or not 0 < value < 1:
                    raise ValueError()
            elif value < minimum:
                raise ValueError()
            return value
        except ValueError:
            ui.error("Enter a decimal number greater than 0 and less than 1, for example 0.05."
                if fraction else "Enter a whole number greater than or equal to %d, without commas." % minimum)


def worker_count(title, explanation, input_fn, default, ceiling=None):
    while True:
        raw = text_input(title, explanation, input_fn, default=default,
                         label=str(default), example=str(default))
        try:
            value = int(raw)
            if value < 1 or (ceiling is not None and value > ceiling):
                raise ValueError()
            return value
        except ValueError:
            ui.error("Enter a whole number from 1 to %d (the global maximum)." % ceiling if ceiling is not None
                     else "Enter a positive whole number without commas; 1 means sequential execution.")


def execution_questions(config, input_fn):
    current = execution_settings(config)
    maximum = worker_count("02. Maximum worker processes", """
        Enter the maximum number of worker processes allowed at the same time
        within a parallel stage. Enter 1 for sequential execution.

        This is a global ceiling, not a RAM limit. Stages run one after another.
        Actual concurrency may be lower depending on available CPUs and tasks.
        The automatic default is available logical CPUs minus one, with a minimum of 1.
    """, input_fn, current["max_workers"])
    separate = choice("03. Set worker limits for individual parallel stages?", """
        Choose whether each parallel stage should have its own worker limit.
        Stage limits cannot exceed the global maximum selected above.
        S03 remains sequential.
    """, ["No — use the global maximum for all parallel stages",
          "Yes — set a limit for each parallel stage"], input_fn,
          default=2 if current["stage_workers"] else 1)
    stages = {}
    if separate == 2:
        for stage, description in PARALLEL_STAGES.items():
            stages[stage] = worker_count(stage + " worker limit — " + description,
                "    Enter the worker limit for %s.\n    Allowed range: 1 to %d. Enter 1 to run this stage sequentially." %
                (stage, maximum), input_fn, min(maximum, current["stage_workers"].get(stage, maximum)), ceiling=maximum)
    config["execution"] = {"max_workers": maximum, "stage_workers": stages}


def detect_source(location, path, input_fn):
    if "://" in location:
        validate_url(location, "reference.source.location")
        return {"kind": "url", "location": location}
    try:
        location = require_relative(location)
    except ValueError as error:
        raise ConfigError("reference.source.location: " + str(error)) from None
    try:
        local = resolve_path(location, path)
    except ValueError as error:
        raise ConfigError("reference.source.location: " + str(error)) from None
    if local.is_dir():
        kind = "chromosome_directory"
    elif any(location.lower().endswith(suffix) for suffix in
            (".fa", ".fasta", ".fna", ".txt", ".gz", ".zip")):
        kind = "fasta"
    else:
        selected = choice("Genome input location — confirm input type", "    The input type could not be determined from this location.",
            ["This will be a FASTA file", "This will be a chromosome directory", "Enter another location"],
            input_fn, default=None)
        if selected == 3:
            return None
        kind = "fasta" if selected == 1 else "chromosome_directory"
    return {"kind": kind, "location": location}


def source_question(reference, path, input_fn, pending_imports=None):
    while True:
        known = suggestions(reference["species"], reference["assembly"])
        title = "06. Genome input location"
        current, previous = discover_genomes(path)
        candidates = current + previous
        explanation = ("    Select an existing genome input, a suggested genome URL, or enter your own path or URL.\n"
                       "    Existing inputs are inspected in input/genome; identity/content verification is still required.\n")
        if known:
            from recombination.core.shared_cache import SharedCache
            from recombination.reference.cache_policy import PROFILE_VERSION
            available = SharedCache(Path(path).resolve().parent.parent).preview(
                PROFILE_VERSION + ":" + canonical_assembly(reference["assembly"]), known["genome"])
            explanation += ("\n    Shared cache: a matching standard genome is registered; integrity is checked during run.\n"
                            if available else "\n    Shared cache: no matching standard genome is registered yet.\n")
            explanation += "    The suggested standard source uses shared data when valid and downloads it only when needed.\n"
        if not current:
            explanation += "\n    No genome FASTA files, compressed genome archives, or chromosome folders were detected in input/genome.\n"
        if not previous:
            explanation += "    No reusable genome inputs were detected in earlier workspace runs.\n"
        options = []
        for candidate in candidates:
            prior = candidate["root"] != Path(path).resolve().parent
            label = ("Reuse from earlier run " + candidate["root"].name if prior else "Use existing genome input")
            label += "\n%s\n%s; %.2f MiB" % (candidate["relative"], candidate["description"], candidate["size"] / 1048576)
            if prior:
                label += "\nSelecting this copies it into this run's input/genome after you confirm Save."
            options.append(label)
        url_option = len(options) + 1 if known else None
        if known:
            options.append("Use the suggested UCSC genome URL for " + reference["assembly"] + "\n" + known["genome"])
        if options:
            options.append("Enter another local path or URL")
            selected = choice(title, explanation, options, input_fn, default=url_option)
            if selected <= len(candidates):
                source, plan = plan_reuse(candidates[selected - 1], path)
                if plan is not None:
                    if pending_imports is None:
                        ui.error("Cross-run reuse requires setup's save step. Use guided setup to select this input.")
                        continue
                    pending_imports[:] = [plan]
                elif pending_imports is not None:
                    pending_imports.clear()
                return source
            if selected == url_option:
                if pending_imports is not None:
                    pending_imports.clear()
                return {"kind": "url", "location": known["genome"]}
        location = text_input(title if not options else "Genome input location — custom path or URL",
            (explanation + "\n" if not options else "") + """
            Enter one of the following:

              • A local FASTA file, optionally compressed with gzip or ZIP.
              • A folder containing separate chromosome sequence files.
              • A complete HTTP or HTTPS download URL.

            Put downloaded genomes or prepared chromosome folders in input/genome
            to make them available as numbered suggestions on a later setup.

            Examples:
              input/genome/hs1.fa.gz
              input/genome/chromosomes
              https://example.org/genome.fa.gz

            The example URL above only illustrates the format.
        """, input_fn)
        try:
            source = detect_source(location, path, input_fn)
            if source:
                if pending_imports is not None:
                    pending_imports.clear()
                return source
        except ConfigError as error:
            ui.error(str(error))


def review_identity(reference, path, input_fn):
    """Return False when the user requests a new source; record explicit overrides."""
    detected = identify_reference(reference["source"], path)
    records = {}
    for field in ("species", "assembly"):
        selected = reference[field]
        reported = detected.get(field)
        status = "not_verified"
        if reported:
            matched = (canonical_assembly(selected) == canonical_assembly(reported) if field == "assembly"
                       else selected.strip().casefold() == reported.strip().casefold())
            if matched:
                status = "matched"
            else:
                section("REFERENCE MISMATCH — " + ("GENOME ASSEMBLY" if field == "assembly" else "SPECIES"), "warning")
                print("\nSelected %s:\n  %s\n\n%s reported by the source:\n  %s\n\nEvidence:\n  %s" %
                      (field, selected, field.capitalize(), reported, detected["evidence"]))
                answer = choice("", "    Choose how to continue:",
                    ["Use the %s reported by the source" % field,
                     "Keep my selected %s and record the mismatch" % field,
                     "Change the genome input location"], input_fn, default=None)
                if answer == 3:
                    reference["verification"] = {}
                    return False
                if answer == 1:
                    reference[field] = reported
                    selected = reported
                    status = "matched"
                else:
                    status = "user_override"
        records[field] = {"status": status, "selected": selected, "reported": reported,
                          "evidence": detected.get("evidence")}
    reference["verification"] = records
    print("\n    Input location:\n      " + ui.styled(display_location(reference["source"]["location"]), "answer"))
    print("    Input type:\n      " + reference["source"]["kind"])
    print("    Species:\n      " + ui.styled(reference["species"], "answer"))
    print("    Assembly:\n      " + ui.styled(reference["assembly"], "answer"))
    if not detected:
        print("    Identification status:\n      Not verified")
    else:
        print("    Identification status:\n      Source identity reviewed; sequence content verification pending.")
    return True


def annotation_question(reference, asset, input_fn, config_path=None):
    sizes = asset == "chromosome_sizes"
    title = "07. Chromosome-length source" if sizes else "08. Cytoband annotation source"
    explanation = ("    Choose how chromosome lengths will be obtained." if sizes else
        "    Choose how cytoband annotations will be obtained.\n\n"
        "    These annotations are used for chromosome bands and centromere-related\n"
        "    visualization and annotation.")
    known = suggestions(reference["species"], reference["assembly"])
    options = []
    if known:
        options.append("Use the matching reference-provider source\nAssembly: %s\nSource: %s" %
                       (reference["assembly"], known[asset]))
    options += ["Enter a local file path or another URL",
                "Calculate lengths from the genome during reference preparation" if sizes else
                "Leave unspecified and resolve during reference preparation"]
    answer = choice(title, explanation, options, input_fn, default=1 if known else 2)
    if known and answer == 1:
        return {"kind": "url", "location": known[asset]}
    if answer == len(options):
        return {"kind": "calculate" if sizes else "deferred", "location": None}
    while True:
        explanation = ("""
            Enter the path or URL of a chromosome-length file.

            Supported input:
              • Project CSV with Chromosome and Size columns.
              • UCSC chromosome-size text with chromosome and length columns.

            Size must be expressed in base pairs.
            The lengths must correspond to the selected genome assembly.
        """ if sizes else """
            Enter the path or URL of a cytoband annotation file.

            Supported input:
              • A five-column tab-separated cytoband file.
              • A supported UCSC cytoband JSON response.

            The tab-separated columns are:
              chromosome, start, end, band name, stain

            Use annotations from the selected genome assembly.
            Coordinates must follow the UCSC 0-based, half-open convention.
        """)
        location = text_input("Chromosome-length source — custom path or URL" if sizes else
                              "Cytoband annotation source — custom path or URL", explanation, input_fn, example=(
            "input/Human_Genome_Chromosomes_length.csv" if sizes else "input/Human_Cytobands.tsv"))
        try:
            if "://" in location:
                validate_url(location, "reference." + asset)
                return {"kind": "url", "location": location}
            location = require_relative(location)
            if config_path is None:
                raise ConfigError("A selected run is required for a local annotation path")
            resolve_path(location, config_path)
            return {"kind": "local", "location": location}
        except (ConfigError, ValueError) as error:
            ui.error(str(error))


def summary(config, path):
    ref = config["reference"]
    section("[8/8] REVIEW AND SAVE")
    def group(title, rows):
        print("\n" + title)
        for name, value in rows:
            print("  %-25s %s" % (name + ":", ui.styled(str(value), "answer")))
    group("Run", [("Title", config["run"]["title"] or "Not set"), ("ID", config["run"]["id"])])
    group("Locations", [("Input file", "input.json"),
                        ("Output folder", config["paths"]["output_dir"])])
    execution = execution_settings(config)
    group("Execution", [("Maximum workers", execution["max_workers"]),
        ("Per-stage limits", "Set" if execution["stage_workers"] else "Not set — inherit global maximum")] +
        [(stage + " worker ceiling", min(execution["max_workers"], execution["stage_workers"].get(stage, execution["max_workers"])))
         for stage in PARALLEL_STAGES])
    def status(field):
        return {"matched": "Matched (source identity)", "user_override": "User override", "not_verified": "Not verified"}[
            ref.get("verification", {}).get(field, {}).get("status", "not_verified")]
    def source(asset):
        value = ref[asset]
        if isinstance(value, dict):
            return display_location(value["location"]) if value["location"] else ("Calculate" if value["kind"] == "calculate" else "Prepare later")
        return value or "Prepare later"
    group("Reference", [("Species", ref["species"]), ("Species verification", status("species")),
        ("Assembly", ref["assembly"]), ("Assembly verification", status("assembly")),
        ("Input type", ref["source"]["kind"]), ("Input location", display_location(ref["source"]["location"])),
        ("Chromosome lengths", source("chromosome_sizes")), ("Cytobands", source("cytobands"))])
    group("Search", [("Chromosomes", ",".join(config["chromosomes"])), ("D3U patterns", ",".join(config["motifs"]))])
    analysis = config["analysis"]
    group("Analysis", [("Bin size", "%s bp" % analysis["bin_size_bp"]),
        ("Local background", "%s bins on each side" % analysis["local_radius_bins"]),
        ("Terminal radius", "%s bp" % analysis["telomere_radius_bp"]),
        ("Pericentromeric radius", "%s bp" % analysis["pericentromere_radius_bp"]),
        ("Significance threshold", analysis["alpha"])])
    outputs = config["outputs"]
    enabled = lambda value: "Enabled" if value else "Disabled"
    group("Requested results", [("D3U tables", enabled(outputs["d3u_tables"])),
        ("D3U statistics", enabled(outputs["statistics"])), ("Circos figures", enabled(outputs["circos"])),
        ("Figure formats", ",".join(outputs["formats"])), ("Figure resolution", "%s DPI" % outputs["dpi"]),
        ("CENP-B analysis", enabled(config["optional_analyses"]["cenp_b"]))])
    for note in validation_notes(config):
        ui.warning(note)


def guided_config(config, path, input_fn=input, pending_imports=None):
    pending_imports = [] if pending_imports is None else pending_imports
    section("NEW ANALYSIS — INPUT SETUP")
    body("""
        This form collects the settings for one analysis run.

        • Press Enter to accept the displayed Default.
        • Required fields without a default must be completed.
        • Enter paths without surrounding quotation marks.
        • Use paths inside this run folder; URL addresses remain unchanged.
        • Press Ctrl+C at any time to cancel setup before saving.
    """)
    print("\nRun ID:\n  %s\n\nInput file:\n  %s\n\nRelative paths will be interpreted from this folder:\n  %s" %
          (config["run"]["id"], "input.json", "."))
    section("[1/8] RUN INFORMATION")
    config["run"]["title"] = text_input("01. Run title",
        "    Enter an optional name to help you recognize this analysis.", input_fn,
        default="", label="Not set — leave empty", example="T2T D3U analysis")
    section("[2/8] EXECUTION SETTINGS")
    execution_questions(config, input_fn)
    section("[3/8] REFERENCE GENOME")
    ref = config["reference"]
    answer = choice("04. Species", "    Select the organism whose genome will be analyzed.",
                    [HUMAN, "Enter another scientific name"], input_fn)
    ref["species"] = HUMAN if answer == 1 else text_input("Species — scientific name", "    Enter the scientific name of the organism.", input_fn)
    if is_human(ref["species"]):
        ref["species"] = HUMAN
        answer = choice("05. Genome assembly", "    Select your reference genome version.\n"
            "    Your sequence and annotation files must belong to this assembly.",
            [ASSEMBLIES["hs1"]["label"], ASSEMBLIES["hg38"]["label"], "Enter another assembly"], input_fn)
        ref["assembly"] = ("hs1", "hg38")[answer - 1] if answer < 3 else canonical_assembly(
            text_input("Genome assembly — custom name or accession", "    Enter the assembly name or accession.", input_fn, example="GCF_000001405.40"))
    else:
        ref["assembly"] = text_input("05. Genome assembly", "    Enter the assembly name or accession.", input_fn)
    while True:
        ref["source"] = source_question(ref, path, input_fn, pending_imports)
        if review_identity(ref, path, input_fn):
            break
    for asset in ("chromosome_sizes", "cytobands"):
        # The path is passed separately so it is never part of persisted fields.
        ref[asset] = annotation_question(ref, asset, input_fn, config_path=path)
    section("[4/8] CHROMOSOMES AND SEQUENCE PATTERNS")
    explanation = """
        Choose the chromosomes to include.
        chrM refers to the mitochondrial genome.

        Selecting chromosomes here records the requested input selection.
        Any analysis-specific chromosome exclusions will be defined separately.
    """
    custom = True
    if is_human(ref["species"]):
        custom = choice("09. Chromosomes to analyze", explanation,
            ["All 25 human chromosomes\nchr1 through chr22, chrX, chrY and chrM", "Enter a custom chromosome list"], input_fn) == 2
    if custom:
        ref_chroms = text_input("Chromosomes to analyze — custom list" if is_human(ref["species"]) else
                               "09. Chromosomes to analyze", "    Enter chromosome names separated by commas.", input_fn, example="chr1,chr2,chrX")
        config["chromosomes"] = [part.strip() for part in ref_chroms.split(",")]
    else:
        config["chromosomes"] = list(CHROMOSOMES)
    answer = choice("10. D3U patterns to search", """
        Choose the repeat patterns to search.
        Each D3U contains three copies of a two-base sequence.

        Examples:
          (AT)3 represents ATATAT
          (TA)3 represents TATATA
    """, ["All 12 D3U patterns in the six orientation pairs\nAC/CA, AG/GA, AT/TA, CG/GC, CT/TC and GT/TG",
           "Enter a custom D3U pattern list"], input_fn)
    if answer == 1:
        config["motifs"] = list(MOTIFS)
    else:
        while True:
            raw = text_input("D3U patterns — custom list",
                "    Enter a non-empty subset of the 12 default D3U patterns, separated by commas.\n"
                "    Allowed patterns: " + ", ".join(MOTIFS) + "\n"
                "    Other patterns and duplicate entries are not allowed.",
                input_fn, example="(AT)3,(TA)3")
            try:
                config["motifs"] = validate_motifs(raw.split(","))
                break
            except ConfigError as error:
                ui.error(str(error))
    section("[5/8] OUTPUT LOCATION")
    answer = choice("11. Output folder", """
        Choose where this run's generated files will be stored.

        The default folder has a unique name associated with this run.
        Keeping it allows subsequent launches to refer to the same location.

        Choose a location separate from your input and reference-data folders.
        An existing folder belonging to another run cannot be used.
    """, ["Use the generated output folder\n" + config["paths"]["output_dir"], "Enter another output folder"], input_fn)
    if answer == 2:
        while True:
            value = text_input("Output folder — custom path", "    Enter an output folder path inside this run folder.", input_fn)
            try:
                candidate = require_relative(value)
                resolved = resolve_path(candidate, path)
                input_folder = resolve_path("input", path)
                if resolved == Path(path).resolve().parent or resolved == input_folder or input_folder in resolved.parents or resolved in input_folder.parents:
                    raise ValueError("Keep the output folder separate from input; enter another path.")
                config["paths"]["output_dir"] = candidate
                break
            except ValueError as error:
                ui.error(str(error))
    section("[6/8] ANALYSIS SETTINGS")
    settings = [
        ("12. Genomic bin size", "bin_size_bp", 1000000, "1000000 bp — 1 Mb", 1, False, """
            Select the width of each genomic counting window in base pairs.

            1000000 bp = 1 Mb
        """),
        ("13. Local background radius", "local_radius_bins", 15, "15 bins on each side", 1, False, """
            Select the maximum number of neighboring bins to use on EACH side
            of a peak when estimating its local background.

            A value of 15 means up to 15 bins before and 15 bins after the peak.
            The peak bin itself is excluded.
            Fewer neighboring bins may be available near chromosome ends.
        """),
        ("14. Terminal-region radius", "telomere_radius_bp", 1000000, "1000000 bp — 1 Mb", 0, False, """
            Select the distance from each chromosome end used to label
            terminal regions.

            This setting controls regional annotation.
        """),
        ("15. Pericentromeric-region radius", "pericentromere_radius_bp", 2500000, "2500000 bp — 2.5 Mb", 0, False, """
            Select the distance from the annotated centromere boundary used
            to label nearby regions as pericentromeric.

            Centromere boundaries are derived from acen cytoband annotations.
        """),
        ("16. Statistical significance threshold", "alpha", 0.05, "0.05", 0, True, """
            Select the threshold for the statistical significance filter.

            The statistical method and testing family will be finalized
            in the statistics development stage.
        """)]
    for title, key, value, label, minimum, fraction, explanation in settings:
        config["analysis"][key] = custom_number(title, explanation, value, label, input_fn, minimum=minimum, fraction=fraction)
    section("[7/8] REQUESTED RESULTS")
    questions = [
        ("17. Export D3U occurrence tables?", "d3u_tables", """
            Save tables describing the detected D3U occurrences.

            Disabling this export does not remove internal data needed
            to produce other selected results.
        """),
        ("18. Generate D3U statistical results?", "statistics", """
            Request genomic bin counts, chromosome-level peaks,
            local statistical tests and significance results.
        """),
        ("19. Generate Circos figures?", "circos", """
            Request circular genome-wide D3U density figures
            and a combined figure panel.
        """)]
    for title, key, explanation in questions:
        config["outputs"][key] = choice(title, explanation, ["Yes", "No"], input_fn) == 1
    answer = choice("20. Figure file formats", """
        Choose the file formats for generated figures.

        These settings apply when the requested figures are generated.
    """, ["PNG and JPG", "PNG only", "JPG only"], input_fn)
    config["outputs"]["formats"] = (["png", "jpg"], ["png"], ["jpg"])[answer - 1]
    config["outputs"]["dpi"] = custom_number("21. Figure resolution", """
        Select the image resolution in dots per inch (DPI).

        Higher values produce larger images and may require more
        memory and processing time.
    """, 600, "600 DPI", input_fn, minimum=1)
    config["optional_analyses"]["cenp_b"] = choice("22. Include CENP-B analysis?", """
        Request an additional search for CENP-B recognition-sequence
        candidates and their distribution relative to cytoband annotations.

        This analysis is separate from D3U analysis.
        Sequence matches alone do not demonstrate protein binding.
    """, ["Yes", "No"], input_fn, default=1) == 1
    validate_config(config, path)
    summary(config, path)
    answer = choice("23. Save these settings?", "", [
        "Save settings\nSave input.json, reserve this run's output folder,\nreload the saved file and check the configuration.",
        "Cancel\nCancel without saving the input file or creating\nthis run's output folder."], input_fn)
    return config if answer == 1 else None
