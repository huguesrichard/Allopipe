"""Run the real Nextflow workflow with deterministic scoring/VEP substitutes."""
import csv
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pandas as pd
import pytest
from tools.version import __version__


ROOT = Path(__file__).resolve().parents[1]
RUN_NAME = "orchestration_test"


@pytest.fixture(scope="session")
def nextflow_runtime(tmp_path_factory):
    executable = shutil.which("nextflow")
    if not executable:
        pytest.skip("Nextflow integration tests require Nextflow")
    cache = Path(os.environ.get("NXF_HOME", str(Path.home() / ".nextflow")))
    framework = cache / "framework"
    if not framework.is_dir():
        pytest.skip("Nextflow integration tests require an already cached runtime (offline execution)")
    runtime = tmp_path_factory.mktemp("nextflow-runtime")
    shutil.copytree(framework, runtime / "framework")
    bcftools = Path(sys.executable).parent / "bcftools"
    if not bcftools.is_file():
        found = shutil.which("bcftools")
        if not found:
            pytest.skip("Nextflow integration tests require bcftools")
        bcftools = Path(found)
    return executable, runtime, bcftools


@pytest.fixture
def workflow(tmp_path, nextflow_runtime):
    executable, runtime, bcftools = nextflow_runtime
    # Isolate reference preparation from real project data and external downloads.
    project = tmp_path / "project"
    project.mkdir()
    shutil.copy2(ROOT / "main.nf", project / "main.nf")
    shutil.copytree(ROOT / "modules", project / "modules")
    (project / "src").symlink_to(ROOT / "src", target_is_directory=True)
    for assembly in ("GRCh37", "GRCh38"):
        refs = project / "data" / "Ensembl" / assembly
        refs.mkdir(parents=True)
        for suffix in ("cdna.all.fa.gz", "pep.all.fa.gz"):
            (refs / f"Homo_sapiens.{assembly}.{suffix}").touch()
        name = f"Homo_sapiens.{assembly}.refseq.tsv.gz" if assembly == "GRCh37" else "Homo_sapiens.GRCh38.116.refseq.tsv.gz"
        (refs / name).touch()
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    multi_vcf = inputs / "cohort.vcf"
    multi_vcf.write_text(
        "##fileformat=VCFv4.2\n##VEP-command-line=vep\n##contig=<ID=1,length=1000>\n"
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC\n"
        "1\t100\t.\tA\tT\t.\tPASS\t.\tGT\t0/0\t0/0\t0/0\n"
        "1\t200\t.\tG\tC\t.\tPASS\t.\tGT\t0/1\t0/1\t0/1\n",
        encoding="utf-8",
    )
    pairs = inputs / "pairs.csv"
    pairs.write_text(
        'donor,recipient,hla\nA,B,"HLA-A02:01,HLA-B07:02"\n'
        "A,C,HLA-A03:01,HLA-C07:02\nC,A,HLA-B*08:01\n", encoding="utf-8",
    )
    binaries = tmp_path / "bin"
    binaries.mkdir()
    for name, target in [("python", ""), ("vep", "vep ")]:
        wrapper = binaries / name
        wrapper.write_text(
            '#!/bin/sh\nexec "$ALLOPIPE_TEST_PYTHON" "$ALLOPIPE_TEST_STUB" '
            + target + '"$@"\n', encoding="utf-8",
        )
        wrapper.chmod(0o755)
    for name in ("netMHCpan", "netMHCIIpan", "netchop"):
        executable_stub = binaries / name
        executable_stub.write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
        executable_stub.chmod(0o755)
    output = tmp_path / "published"
    config = tmp_path / "test.config"
    config.write_text(
        "process.executor = 'local'\nprocess.maxForks = 2\n"
        "process.container = null\nprocess.shell = ['/bin/bash', '-euo', 'pipefail']\n"
        "docker.enabled = false\nsingularity.enabled = false\nconda.enabled = false\n"
        "params.vep_version = 'release_116.2'\nparams.vep_cache = '/unused'\nparams.ensembl_release = null\n"
        "params.frameshift = false\nparams.frameshift_plugin_path = null\n"
        "params.force_overwrite = false\nparams.allo_count_opts = ''\nparams.allo_affinity_opts = ''\n",
        encoding="utf-8",
    )
    env = dict(os.environ)
    tool_names = ("netMHCpan", "netMHCIIpan", "netchop")
    base_path = os.pathsep.join(
        directory for directory in env.get("PATH", "").split(os.pathsep)
        if directory and not any((Path(directory) / name).exists() for name in tool_names)
    )
    env.update({
        "NXF_HOME": str(runtime), "NXF_OFFLINE": "true", "NXF_ANSI_LOG": "false",
        "NXF_DISABLE_CHECK_LATEST": "true", "ALLOPIPE_TEST_PYTHON": sys.executable,
        "ALLOPIPE_TEST_STUB": str(ROOT / "tests" / "fixtures" / "nextflow_task_stub.py"),
        "PATH": str(binaries) + os.pathsep + str(bcftools.parent) + os.pathsep + base_path,
    })

    def run(*extra, csv_text=None, skip_vep=True, mode="cohort"):
        if csv_text is not None:
            pairs.write_text(csv_text, encoding="utf-8")
        command = [
            executable, "-C", str(config), "run", str(project / "main.nf"),
            "-work-dir", str(tmp_path / "work"), "-with-trace", str(tmp_path / "trace.tsv"),
            "--mode", mode, "--run_name", RUN_NAME, "--orientation", "dr",
            "--imputation", "imputation", "--assembly", "GRCh38",
            "--output_dir", str(output), "--multi_vcf", str(multi_vcf), "--pairs", str(pairs),
            "--skip_vep_annotation", str(skip_vep).lower(), *extra,
        ]
        if mode == "pair":
            for sample in ["A", "B"]:
                selected = inputs / f"{sample}.vcf"
                extraction = subprocess.run([
                    str(bcftools), "view", "-s", sample, "-O", "v", "-o", str(selected), str(multi_vcf),
                ], capture_output=True, text=True, timeout=30)
                assert extraction.returncode == 0, extraction.stderr
            command += ["--donor", str(inputs / "A.vcf"), "--recipient", str(inputs / "B.vcf")]
        result = subprocess.run(command, cwd=tmp_path, env=env, capture_output=True, text=True, timeout=60)
        (tmp_path / "last-run.stdout").write_text(result.stdout, encoding="utf-8")
        (tmp_path / "last-run.stderr").write_text(result.stderr, encoding="utf-8")
        return result

    return run, output / "runs" / RUN_NAME, tmp_path


def test_invalid_assembly_stops_before_creating_output(workflow):
    run, published, _ = workflow
    result = run("--assembly", "invalid")
    assert result.returncode != 0
    assert "--assembly must be GRCh37 or GRCh38" in result.stdout + result.stderr
    assert not published.exists()


@pytest.mark.parametrize("options, expected", [
    (("--allo_affinity_opts", "--lenght 9"), "unrecognized arguments: --lenght 9"),
    (("--allo_affinity_opts", "--length 7"), "not supported by netMHCpan"),
    (("--allo_count_opts", "--min_dp 500 --max_dp 20"), "minimal Depth"),
])
def test_invalid_scoring_options_do_not_overwrite_or_start_pipeline(workflow, options, expected):
    run, published, folder = workflow
    published.mkdir(parents=True)
    sentinel = published / "keep.txt"
    sentinel.write_text("keep")
    result = run("--force_overwrite", *options)
    assert result.returncode != 0
    assert expected in result.stdout + result.stderr
    assert sentinel.read_text() == "keep"
    scripts = [p.read_text() for p in (folder / "work").rglob(".command.sh")]
    assert not any("prepare_ensembl.py" in script or "ams_pipeline.py" in script for script in scripts)


def test_invalid_hla_in_later_pair_is_rejected_before_count(workflow):
    run, _, folder = workflow
    result = run(csv_text="donor,recipient,hla\nA,B,HLA-A*02:01\nA,C,typo\n")
    assert result.returncode != 0
    assert "argument validation failed for P2" in result.stdout + result.stderr
    scripts = [p.read_text() for p in (folder / "work").rglob(".command.sh")]
    assert not any("ams_pipeline.py" in script for script in scripts)


def test_missing_executable_stops_before_overwrite_and_count(workflow):
    run, published, folder = workflow
    (folder / "bin" / "netMHCpan").unlink()
    published.mkdir(parents=True)
    sentinel = published / "keep.txt"
    sentinel.write_text("keep")
    result = run("--force_overwrite")
    assert result.returncode != 0
    assert "required executable 'netMHCpan' was not found" in result.stdout + result.stderr
    assert sentinel.read_text() == "keep"
    scripts = [p.read_text() for p in (folder / "work").rglob(".command.sh")]
    assert not any("prepare_ensembl.py" in script or "ams_pipeline.py" in script for script in scripts)


def test_cleavage_dry_run_requires_netchop_but_not_netmhcpan(workflow):
    run, published, folder = workflow
    (folder / "bin" / "netMHCpan").unlink()
    (folder / "bin" / "netchop").unlink()
    result = run("--allo_affinity_opts", "--dry_run --cleavage")
    assert result.returncode != 0
    output = result.stdout + result.stderr
    assert "required executable 'netchop' was not found" in output
    assert "required executable 'netMHCpan' was not found" not in output
    assert not published.exists()


def test_dry_run_without_cleavage_does_not_require_affinity_executables(workflow):
    run, _, folder = workflow
    for name in ("netMHCpan", "netMHCIIpan", "netchop"):
        (folder / "bin" / name).unlink()
    result = run("--hla_typing", "HLA-A*02:01", "--allo_affinity_opts", "--dry_run --length 9", mode="pair")
    assert result.returncode == 0, result.stdout + result.stderr


def test_executable_from_before_script_is_visible_to_preflight(workflow):
    run, _, folder = workflow
    (folder / "bin" / "netMHCpan").unlink()
    module_bin = folder / "module-bin"
    module_bin.mkdir()
    executable = module_bin / "netMHCpan"
    executable.write_text("#!/bin/sh\nexit 0\n")
    executable.chmod(0o755)
    config = folder / "test.config"
    with config.open("a") as handle:
        handle.write(f"process.beforeScript = 'export PATH={module_bin}:$PATH'\n")
    result = run("--hla_typing", "HLA-A*02:01", mode="pair")
    assert result.returncode == 0, result.stdout + result.stderr


def test_validated_options_are_passed_to_scoring_tasks(workflow):
    run, _, folder = workflow
    result = run("--hla_typing", "HLA-A*02:01", "--allo_count_opts", '--min_dp "30"',
                 "--allo_affinity_opts", '--length "10"', mode="pair")
    assert result.returncode == 0, result.stdout + result.stderr
    scripts = [p.read_text() for p in (folder / "work").rglob(".command.sh")]
    assert any("ams_pipeline.py" in script and "--min_dp 30" in script for script in scripts)
    assert any("aams_pipeline.py" in script and "--length 10" in script for script in scripts)


def test_unannotated_vcf_does_not_overwrite_existing_run(workflow):
    run, published, folder = workflow
    vcf = folder / "inputs" / "cohort.vcf"
    vcf.write_text(vcf.read_text().replace("##VEP-command-line=vep\n", ""))
    published.mkdir(parents=True)
    sentinel = published / "keep.txt"
    sentinel.write_text("keep")
    result = run("--force_overwrite")
    assert result.returncode != 0
    assert "missing ##VEP-command-line header" in result.stdout + result.stderr
    assert str(vcf) in result.stdout + result.stderr
    assert sentinel.read_text() == "keep"
    assert not list((folder / "work").rglob(".command.sh"))


def test_preannotated_compressed_vcf_is_accepted(workflow):
    run, _, folder = workflow
    vcf = folder / "inputs" / "cohort.vcf"
    compressed = vcf.with_suffix(".vcf.gz")
    with gzip.open(compressed, "wt") as output:
        output.write(vcf.read_text())
    result = run("--multi_vcf", str(compressed))
    assert result.returncode == 0, result.stdout + result.stderr


def test_invalid_assembly_does_not_overwrite_existing_run(workflow):
    run, published, folder = workflow
    published.mkdir(parents=True)
    sentinel = published / "keep.txt"
    sentinel.write_text("keep", encoding="utf-8")

    result = run("--assembly", "invalid", "--force_overwrite")

    assert result.returncode != 0
    assert "--assembly must be GRCh37 or GRCh38" in result.stdout + result.stderr
    assert sentinel.read_text(encoding="utf-8") == "keep"
    assert not list((folder / "work").rglob(".command.sh"))


@pytest.mark.parametrize("options, expected_release", [
    ((), "116"),
    (("--vep_version", "release_113.4"), "113"),
    (("--vep_version", "custom-tag", "--ensembl_release", "111"), "111"),
])
def test_reference_release_defaults_to_vep_tag_and_allows_override(workflow, options, expected_release):
    run, _, folder = workflow
    result = run("--assembly", "GRCh37", "--hla_typing", "HLA-A02:01,HLA-B07:02", *options, mode="pair", skip_vep=False)
    assert result.returncode == 0, result.stdout + result.stderr
    scripts = [p.read_text(encoding="utf-8") for p in (folder / "work").rglob(".command.sh")]
    preparation = [s for s in scripts if "prepare_ensembl.py" in s]
    assert len(preparation) == 1
    assert f"--release '{expected_release}'" in preparation[0]


def test_unrecognized_vep_tag_requires_explicit_reference_release(workflow):
    run, published, folder = workflow
    result = run("--vep_version", "custom-tag")
    assert result.returncode != 0
    assert "cannot derive Ensembl release" in result.stdout + result.stderr
    assert not published.exists()
    assert not list((folder / "work").rglob(".command.sh"))


@pytest.mark.parametrize("release", ["0", "invalid"])
def test_invalid_reference_release_stops_before_creating_output(workflow, release):
    run, published, _ = workflow
    result = run("--ensembl_release", release)
    assert result.returncode != 0
    assert "--ensembl_release must be a positive integer" in result.stdout + result.stderr
    assert not published.exists()


@pytest.mark.parametrize("assembly", ["GRCh37", "GRCh38"])
def test_assembly_is_passed_to_vep_and_reference_directory(workflow, assembly):
    run, _, folder = workflow
    result = run("--assembly", assembly, "--hla_typing", "HLA-A02:01,HLA-B07:02", mode="pair", skip_vep=False)
    assert result.returncode == 0, result.stdout + result.stderr

    scripts = [path.read_text(encoding="utf-8") for path in (folder / "work").rglob(".command.sh")]
    vep_scripts = [script for script in scripts if "--assembly" in script and "--dir_cache" in script]
    affinity_scripts = [script for script in scripts if "aams_pipeline.py" in script]
    assert len(vep_scripts) == 2
    assert all(f"--assembly {assembly}" in script for script in vep_scripts)
    assert len(affinity_scripts) == 1
    assert f'-d "{folder / "project" / "data" / "Ensembl" / assembly}"' in affinity_scripts[0]


@pytest.mark.parametrize("skip_vep", [True, False], ids=["preannotated", "vep-stage"])
def test_cohort_routes_shared_samples_and_per_pair_hla_and_publishes_results(workflow, skip_vep):
    run, published, folder = workflow
    result = run(skip_vep=skip_vep)
    assert result.returncode == 0, result.stdout + result.stderr
    version_message = f"AlloPipe v{__version__}"
    console = result.stdout.splitlines()
    version_index = console.index(version_message)
    assert console.count(version_message) == 1
    assert console[version_index - 1].startswith("Launching ")
    assert console[version_index + 1].startswith("INFO: Update check unavailable.")
    assert "https://github.com/huguesrichard/Allopipe/releases/latest" not in result.stdout
    expected_pairs = [
        ("P1", "A", "B", "HLA-A02:01,HLA-B07:02"),
        ("P2", "A", "C", "HLA-A03:01,HLA-C07:02"),
        ("P3", "C", "A", "HLA-B*08:01"),
    ]
    for pair, donor, recipient, hla in expected_pairs:
        run_log = (published / "logs" / f"{pair}_run.log").read_text().splitlines()
        assert run_log[0] == f"AlloPipe_version: v{__version__} (latest: unavailable)"
        count = json.loads((published / "logs" / f"{pair}_count.json").read_text())
        affinity = json.loads((published / "logs" / f"{pair}_affinity.json").read_text())
        assert count["pair"] == affinity["pair"] == pair
        assert count["donor"] == donor and count["recipient"] == recipient
        assert affinity == dict(count, hla=hla, ensembl_exists=True)
        assert count["output_dir"] == str(published.parent.parent)
        assert count["orientation"] == "dr" and count["imputation"] == "imputation"
        assert count["frameshift"] is False
        assert count["mode"] == "cohort"
        assert (published / "plots" / f"{pair}_pie_chart.png").read_bytes() == b"pair plot placeholder"
        assert "--run_name" in count["nextflow_command"]
        assert count["donor_vcf"] == f"{donor}.vcf.gz"
        assert count["recipient_vcf"] == f"{recipient}.vcf.gz"
    for table in (published / "run_tables").glob("*0_*.tsv"):
        assert pd.read_csv(table, sep="\t")["POS"].tolist() == [100, 200]
    ams = pd.read_csv(published / "AMS" / "test" / "AMS_df.tsv", sep="\t")
    assert ams["pair"].tolist() == ["P1", "P2", "P3"]
    assert ams["ams_raw"].tolist() == ams["ams_norm"].tolist() == [1, 2, 3]
    assert (published / "plots" / "distrib.png").is_file()
    aams = pd.read_csv(published / "AAMS" / "test" / "AAMS_df.tsv", sep="\t")
    pd.testing.assert_frame_equal(aams, pd.DataFrame({"pair": ["P1", "P2", "P3"], "aams": [10, 20, 30]}))
    assert {path.name for path in (published / "vcf_indiv").iterdir()} == {
        f"{sample}.vcf.gz{suffix}" for sample in ["A", "B", "C"] for suffix in ["", ".tbi"]
    }
    with (folder / "trace.tsv").open() as handle:
        trace = list(csv.DictReader(handle, delimiter="\t"))
    assert sum("PREPARE_ENSEMBL" in row["name"] for row in trace) == 1
    assert sum("EXTRACT_SAMPLE" in row["name"] for row in trace) == 3
    assert sum("ALLO_COUNT" in row["name"] for row in trace) == 3
    assert sum("ALLO_AFFINITY" in row["name"] for row in trace) == 3
    assert sum("NORMALIZE_COHORT" in row["name"] for row in trace) == 1
    assert sum("VEP_ANNOTATION" in row["name"] for row in trace) == (0 if skip_vep else 1)
    assert bool(list((published / "vcf_vep").glob("*.vcf.gz"))) == (not skip_vep)
    assert bool(list((published / "vcf_vep").glob("*_VEP.vcf.gz_summary.html"))) == (not skip_vep)


@pytest.mark.parametrize("csv_text,error", [
    ("donor,recipient,hla\n", "header and at least one donor/recipient row"),
    ("sample,recipient,hla\nA,B,HLA-A02:01\n", "donor and recipient columns"),
    ("donor,recipient\nA,B\n", "an hla column"),
    ("donor,hla,recipient\nA,HLA-A02:01,B\n", "hla as the last column"),
    ("donor,recipient,hla\nA\n", "row 2 is missing donor/recipient values"),
    ("donor,recipient,hla\nA,B,\n", "row 2 has an empty hla value"),
])
def test_invalid_pair_csv_fails_before_launching_tasks(workflow, csv_text, error):
    run, published, folder = workflow
    result = run(csv_text=csv_text)
    assert result.returncode != 0
    assert error in result.stdout + result.stderr
    assert not published.exists()
    assert not list((folder / "work").rglob(".command.sh"))


def test_existing_run_is_refused_without_overwrite(workflow):
    run, published, _ = workflow
    published.mkdir(parents=True)
    sentinel = published / "keep.txt"
    sentinel.write_text("keep", encoding="utf-8")
    result = run()
    assert result.returncode != 0
    assert "output run directory already exists" in result.stdout + result.stderr
    assert sentinel.read_text() == "keep"


def test_resume_reuses_sample_extraction_and_publishes_results(workflow):
    run, published, folder = workflow
    first = run()
    assert first.returncode == 0, first.stdout + first.stderr
    # Remove the previous trace only; the Nextflow task cache remains intact.
    (folder / "trace.tsv").unlink()
    resumed = run("-resume")
    assert resumed.returncode == 0, resumed.stdout + resumed.stderr
    assert "RESUME: keeping existing output run directory" in resumed.stdout + resumed.stderr
    with (folder / "trace.tsv").open() as handle:
        trace = list(csv.DictReader(handle, delimiter="\t"))
    extracted = [row for row in trace if "EXTRACT_SAMPLE" in row["name"]]
    assert len(extracted) == 3 and all(row["status"] == "CACHED" for row in extracted)
    # Count receives workflow.commandLine, which changes when -resume is added;
    # do not require all downstream stages to retain the same cache key.
    assert (published / "AMS" / "test" / "AMS_df.tsv").is_file()


def test_force_overwrite_replaces_only_the_selected_run(workflow):
    run, published, _ = workflow
    published.mkdir(parents=True)
    stale = published / "stale.txt"
    stale.write_text("old", encoding="utf-8")
    other_run = published.parent / "other_run"
    other_run.mkdir()
    sentinel = other_run / "keep.txt"
    sentinel.write_text("keep", encoding="utf-8")
    result = run("--force_overwrite")
    assert result.returncode == 0, result.stdout + result.stderr
    assert not stale.exists()
    assert (published / "AMS" / "test" / "AMS_df.tsv").is_file()
    assert sentinel.read_text() == "keep"


@pytest.mark.parametrize("kind", ["file", "symlink"])
def test_force_overwrite_refuses_non_directory_or_symlink(workflow, kind):
    run, published, folder = workflow
    published.parent.mkdir(parents=True)
    protected_dir = folder / "untouched"
    protected_dir.mkdir()
    target = protected_dir / "keep.txt"
    target.write_text("keep", encoding="utf-8")
    if kind == "file":
        published.write_text("keep", encoding="utf-8")
    else:
        published.symlink_to(protected_dir, target_is_directory=True)
    result = run("--force_overwrite")
    assert result.returncode != 0
    assert "refusing to overwrite" in result.stdout + result.stderr
    assert target.read_text() == "keep"
    if kind == "symlink":
        assert published.is_symlink()
        assert (published / "keep.txt").read_text() == "keep"
    else:
        assert published.is_file() and published.read_text() == "keep"


def test_run_name_cannot_escape_the_output_directory(workflow):
    run, published, _ = workflow
    neighbour = published.parent.parent / "escape"
    neighbour.mkdir(parents=True)
    sentinel = neighbour / "keep.txt"
    sentinel.write_text("keep", encoding="utf-8")
    result = run("--run_name", "../escape", "--force_overwrite")
    assert result.returncode != 0
    assert "must be a single directory name, not a path" in result.stdout + result.stderr
    assert sentinel.read_text() == "keep"
    assert not published.exists()


def test_pair_mode_routes_single_donor_recipient_without_cohort_normalization(workflow):
    run, published, folder = workflow
    result = run("--hla_typing", "HLA-A02:01,HLA-B07:02", mode="pair")
    assert result.returncode == 0, result.stdout + result.stderr
    count = json.loads((published / "logs" / "count.json").read_text())
    affinity = json.loads((published / "logs" / "affinity.json").read_text())
    assert count["pair"] == ""
    assert count["mode"] == "pair"
    assert (published / "plots" / "pie_chart.png").read_bytes() == b"pair plot placeholder"
    assert count["donor"] == "A" and count["recipient"] == "B"
    assert count["donor_vcf"] == "A.vcf" and count["recipient_vcf"] == "B.vcf"
    assert affinity == dict(count, hla="HLA-A02:01,HLA-B07:02", ensembl_exists=True)
    assert (published / "AMS" / "test" / "AMS.pkl").is_file()
    assert (published / "AAMS" / "test" / "AAMS_df.pkl").is_file()
    assert not (published / "AMS" / "test" / "AMS_df.tsv").exists()
    assert (published / "plots" / "distrib.png").is_file()
    with (folder / "trace.tsv").open() as handle:
        trace = list(csv.DictReader(handle, delimiter="\t"))
    assert len(trace) == 4
    assert all(any(stage in row["name"] for stage in ("CHECK_ARGUMENTS_AND_TOOLS", "PREPARE_ENSEMBL", "ALLO_COUNT", "ALLO_AFFINITY")) for row in trace)


@pytest.mark.parametrize("mode", ["pair", "cohort"])
@pytest.mark.parametrize("skip_vep", [True, False])
def test_bed_filter_routes_variants_before_annotation_or_from_annotated_input(workflow, mode, skip_vep):
    import gzip

    run, published, folder = workflow
    bed = folder / "targets.bed"
    # BED coordinates are zero-based, half-open: keep position 200, not 100.
    bed.write_text("1\t199\t200\n", encoding="utf-8")
    args = ["--bed_filter", "--bed_file", str(bed)]
    if mode == "pair":
        args += ["--hla_typing", "HLA-A*02:01"]
    result = run(*args, mode=mode, skip_vep=skip_vep)
    assert result.returncode == 0, result.stdout + result.stderr
    vcfs = sorted((published / "vcf_vep").glob("*_bed.vcf.gz"))
    assert len(vcfs) == (2 if mode == "pair" else 1)
    for vcf in vcfs:
        assert Path(str(vcf) + ".tbi").is_file()
        with gzip.open(vcf, "rt") as handle:
            assert [line.split("\t")[1] for line in handle if not line.startswith("#")] == ["200"]
    tables = list((published / "run_tables").glob("*0_*.tsv"))
    assert tables
    for table in tables:
        assert pd.read_csv(table, sep="\t")["POS"].tolist() == [200]
    for log in (published / "logs").glob("*count.json"):
        count = json.loads(log.read_text())
        if mode == "pair":
            suffix = "_bed.vcf.gz" if skip_vep else "_bed_VEP.vcf.gz"
            assert count["donor_vcf"] == "A" + suffix
            assert count["recipient_vcf"] == "B" + suffix
        else:
            assert count["donor_vcf"] == count["donor"] + ".vcf.gz"
            assert count["recipient_vcf"] == count["recipient"] + ".vcf.gz"
    if not skip_vep:
        annotated = list((published / "vcf_vep").glob("*_VEP.vcf.gz"))
        assert len(annotated) == len(vcfs)
        for vcf in annotated:
            with gzip.open(vcf, "rt") as handle:
                assert [line.split("\t")[1] for line in handle if not line.startswith("#")] == ["200"]
    with (folder / "trace.tsv").open() as handle:
        trace = list(csv.DictReader(handle, delimiter="\t"))
    assert sum("FILTER_BED" in row["name"] for row in trace) == len(vcfs)
