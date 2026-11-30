import gzip
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[2]


def test_project_config_with_strict_parser(tmp_path):
    if not shutil.which("nextflow"):
        pytest.skip("Config test requires Nextflow on PATH")

    result = subprocess.run(
        ["nextflow", "-C", str(ROOT / "nextflow.config"), "config", "-flat"],
        cwd=tmp_path, text=True, capture_output=True, timeout=120,
        env={**os.environ, "NXF_SYNTAX_PARSER": "v2"},
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "workflow.output.mode" in result.stdout


@pytest.mark.parametrize("mode,valid", [("copy", True), ("link", True), ("invalid", False)])
def test_publish_mode_validation(tmp_path, mode, valid):
    if not shutil.which("nextflow"):
        pytest.skip("Workflow test requires Nextflow on PATH")

    script = tmp_path / "main.nf"
    script.write_text(
        "workflow {\n"
        "    WorkflowUtils.validatePublishMode(params.publish_mode)\n"
        "}\n"
    )
    (tmp_path / "lib").symlink_to(ROOT / "lib", target_is_directory=True)
    config = tmp_path / "test.config"
    config.write_text(f"params.publish_mode = '{mode}'\n")
    result = subprocess.run(
        ["nextflow", "-C", str(config), "run", str(script), "-ansi-log", "false"],
        cwd=tmp_path, text=True, capture_output=True, timeout=120,
    )
    assert (result.returncode == 0) == valid, result.stdout + result.stderr
    if not valid:
        assert "Invalid --publish_mode 'invalid'" in result.stdout + result.stderr


@pytest.mark.parametrize("workflow", ["main.nf", "entry_points/call_variants.nf"])
@pytest.mark.parametrize(
    "minimum,maximum,depth,expected",
    [
        ("0.3", "2.0", 10.0, (3.0, 20.0)),
        ("3", "20", 10.0, (3.0, 20.0)),
        ("0.3", "2.0", 0.1, (1.0, 2.0)),
    ],
)
def test_depth_cutoffs_with_string_params(
    tmp_path, workflow, minimum, maximum, depth, expected
):
    if not shutil.which("nextflow"):
        pytest.skip("Workflow test requires Nextflow on PATH")

    source = (ROOT / workflow).read_text()
    initialization = "\n".join(
        line for line in source.splitlines()
        if "WorkflowUtils.parseNumericParam(params.min_depth)" in line
        or "WorkflowUtils.parseNumericParam(params.max_depth)" in line
    )
    start = source.index("depth_cutoffs = sample_depths")
    end = source.index(".combine(parse_region_depths.out.sample_depth_beds", start)
    cutoffs = source[start:end]
    script = tmp_path / "cutoffs.nf"
    script.write_text(
        "workflow {\n"
        + initialization + "\n"
        + f"sample_depths = channel.of(tuple('sample', {depth}, 0, 0, 0, 'unknown'))\n"
        + cutoffs
        + '\ndepth_cutoffs.view { sample, minimum, maximum, sex -> '
        + '"CUTOFFS|${minimum}|${maximum}" }\n'
        + "}\n"
    )
    (tmp_path / "lib").symlink_to(ROOT / "lib", target_is_directory=True)
    config = tmp_path / "test.config"
    config.write_text(
        f"params.min_depth = '{minimum}'\nparams.max_depth = '{maximum}'\n"
    )
    result = subprocess.run(
        ["nextflow", "-C", str(config), "run", str(script), "-ansi-log", "false"],
        cwd=tmp_path, text=True, capture_output=True, timeout=120,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    match = re.search(r"CUTOFFS\|([\d.]+)\|([\d.]+)", result.stdout)
    assert match, result.stdout
    assert tuple(map(float, match.groups())) == expected


@pytest.mark.parametrize(
    "mode,skip,variant_calling,config_mode,downsample",
    [
        ("map_only", "false", False, False, False),
        ("map_only", "false", False, True, True),
        ("map_and_call", "true", False, False, False),
        ("map_and_call", "false", True, False, False),
    ],
)
def test_mapping_mode_workflow_graph(
    tmp_path, mode, skip, variant_calling, config_mode, downsample
):
    if not shutil.which("nextflow"):
        pytest.skip("Workflow test requires Nextflow on PATH")

    reference = tmp_path / "reference.fa"
    reference.write_text(">chr1\nACGT\n")
    sheet = tmp_path / "samples.csv"
    sheet.write_text("sample_id,data_type,library,read_1,read_2\n")
    config = tmp_path / "test.config"
    config.write_text(
        "conda.enabled = false\n"
        + (f"params.mode = '{mode}'\n" if config_mode else "")
    )
    mode_args = [] if config_mode else ["--mode", mode]
    downsample_args = ["--downsample_bams", "true"] if downsample else []
    script = ROOT / "main.nf"
    if not variant_calling:
        # Inject a precomputed mask into the empty-input run to test publication.
        mask = tmp_path / "sample.callable_regions.bed.gz"
        mask.write_bytes(gzip.compress(b"chr1\t0\t4\n"))
        script = tmp_path / "main.nf"
        script.write_text(
            (ROOT / "main.nf").read_text()
            .replace("from './", f"from '{ROOT}/")
            .replace(
                "callable_regions_ch = PROCESS_BAMS.out.callable_regions",
                "callable_regions_ch = PROCESS_BAMS.out.callable_regions"
                f".mix(channel.value(tuple('sample', file('{mask}'))))",
            )
        )
        (tmp_path / "lib").symlink_to(ROOT / "lib", target_is_directory=True)
    result = subprocess.run(
        [
            "nextflow", "-c", str(ROOT / "nextflow.config"), "-c", str(config),
            "run", str(script),
            "-stub-run", "-ansi-log", "false", "-with-dag", str(tmp_path / "dag.dot"),
            "--outdir", str(tmp_path / "output"),
            *mode_args, "--skip_variant_calling", skip, *downsample_args,
            "--input", str(sheet),
            "--reference", str(reference),
        ],
        cwd=tmp_path, text=True, capture_output=True, timeout=180,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    log = (tmp_path / ".nextflow.log").read_text()
    processes = set(re.findall(r"Creating process '([^']+)'", log))
    assert "PREPROCESS_MODERN:fastp" in processes
    assert "PROCESS_BAMS:samtools_merge" in processes
    assert "INDEX_REFERENCE:bwa_index" in processes
    assert any(p.startswith("MAP_MODERN:") for p in processes)
    assert any(p.startswith("VARIANT_CALLING:") for p in processes) == variant_calling
    assert any(p.startswith("VARIANT_FILTERS:") for p in processes) == variant_calling
    assert ("PROCESS_BAMS:samtools_downsample" in processes) == downsample
    if not variant_calling:
        genotypes = tmp_path / "output" / "03_genotypes"
        published_mask = genotypes / "02_maskfiles" / mask.name
        assert published_mask.read_bytes() == mask.read_bytes()
        assert list(genotypes.rglob("*.*")) == [published_mask]
        assert not (genotypes / "00_raw_variants").exists()
        assert not (genotypes / "01_filtered_variants").exists()


@pytest.mark.parametrize(
    "mode,mapper,historical,expected_indexes",
    [
        ("map_only", "bwa_mem", False, {"bwa_index"}),
        ("map_only", "minibwa", False, {"minibwa_index"}),
        ("map_only", "minibwa", True, {"bwa_index", "minibwa_index"}),
        ("map_and_call", "minibwa", True, {"bwa_index", "minibwa_index"}),
        ("call_variants", "bwa_mem", False, set()),
    ],
)
def test_reference_indexes_for_mapping_modes(tmp_path, mode, mapper, historical, expected_indexes):
    if not shutil.which("nextflow"):
        pytest.skip("Workflow test requires Nextflow on PATH")

    script = tmp_path / "index.nf"
    script.write_text(
        f"include {{ INDEX_REFERENCE }} from '{ROOT / 'subworkflows/index_reference'}'\n"
        "workflow {\n"
        f"    INDEX_REFERENCE(channel.empty(), null, 20, [], [], [], [], {str(historical).lower()})\n"
        "}\n"
    )
    config = tmp_path / "test.config"
    config.write_text(
        f"params.mode = '{mode}'\n"
        f"params.modern_mapper = '{mapper}'\n"
        "params.historical_mapper = 'bwa_mem'\n"
        "conda.enabled = false\n"
    )
    result = subprocess.run(
        ["nextflow", "-C", str(config), "run", str(script), "-ansi-log", "false"],
        cwd=tmp_path, text=True, capture_output=True, timeout=90,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    log = (tmp_path / ".nextflow.log").read_text()
    processes = set(re.findall(r"Creating process '([^']+)'", log))
    for index in ("bwa_index", "minibwa_index"):
        assert (f"INDEX_REFERENCE:{index}" in processes) == (index in expected_indexes)
