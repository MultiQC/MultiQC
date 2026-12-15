import logging

from multiqc.base_module import BaseMultiqcModule, ModuleNoSamplesFound

from .extract import parse_ccnv_extract
from .predict import parse_ccnv_predict
from .ref_gc import parse_ccnv_ref_gc
from .reference import parse_ccnv_reference

log = logging.getLogger(__name__)


class MultiqcModule(BaseMultiqcModule):
    """
    [ccnv](https://github.com/matthdsm/ccnv) performs copy-number analysis for whole-genome
    sequencing across germline and prenatal (NIPT/cfDNA) workflows. Full documentation is
    available at [matthdsm.github.io/ccnv](https://matthdsm.github.io/ccnv/).

    This module parses the stage-tagged structured QC JSON files written by:

    - `ccnv extract` (`<prefix>.ccnv.extract_qc.json`, schema version `2.0.0`): binning layout,
      paired-end status, target-contig read accounting (kept autosomal/sex reads, mate
      deduplication, quality filter drops), and pre-analytical fragmentomics metrics and warnings.
    - `ccnv predict` (`<prefix>.ccnv.predict_qc.json`, schema version `2.0.0`): read filtering
      drops, bin usability, genomic inflation (`lambda_gc`), CNV gain/loss/discordant segment
      counts, pre-analytical fragmentomics metrics and warnings, and prenatal fetal fraction
      estimators, sex chromosome aneuploidy (SCA), twin classification, segment origin breakdown,
      and limits of detection.
    - `ccnv ref-gc` (`<prefix>.ccnv.ref_gc_qc.json`, schema version `2.0.0`): pre-parsed FASTA
      GC track binning layout, contig count and combined length, valid vs. masked bin counts,
      and mean GC content.
    - `ccnv reference` and `ccnv ref-qc` (`<prefix>.ccnv.reference_qc.json` and
      `<prefix>.ccnv.ref_qc.json`): overall and per-branch usability verdicts (`PASS`, `WARN`,
      `FAIL`), bin masking and prototype distance dispersion, cohort sex composition,
      sex-inference signal fractions, pre-reference cohort anomaly screening summaries, and
      prenatal reference calibration metrics.

    Software versions are recorded automatically from the optional `run.version` provenance block
    when present.

    #### Generating compatible output

    ```bash
    # Extract a BAM or CRAM into binned sample Parquet (.ccnv and .ccnv.extract_qc.json)
    ccnv extract sample.bam --prefix sample1 --bin-size 5000

    # Pre-parse a reference FASTA into a reusable GC track (.gc.ccnv and .ccnv.ref_gc_qc.json)
    ccnv ref-gc genome.fa --prefix ref_gc --bin-size 5000

    # Build a cohort or flat FASTA reference (.ccnv and .ccnv.reference_qc.json)
    ccnv reference --samplesheet cohort.yaml --prefix ref_hg38 --mode germline
    ccnv reference --fasta genome.fa --prefix flat_ref --bin-size 100000

    # Re-evaluate QC on an existing reference (.ccnv.ref_qc.json)
    ccnv ref-qc ref_hg38.ccnv --prefix ref_hg38

    # Call CNVs on a sample (.ccnv.predict_qc.json alongside BED/VCF/HTML outputs)
    ccnv predict sample1.ccnv ref_hg38.ccnv --prefix sample1 --mode germline
    ccnv predict sample1.ccnv ref_prenatal.ccnv --prefix sample1 --mode prenatal
    ```

    #### Report layout

    Per-sample `ccnv extract` and `ccnv predict` metrics are added to the General Statistics table
    under separate subtool namespaces (`ccnv: extract` and `ccnv: predict`), while
    `ccnv ref-gc`, `ccnv reference`, and `ccnv ref-qc` outputs appear in dedicated reference
    sections so reference models and GC tracks do not mix with sample rows when present in the
    same run.
    """

    def __init__(self) -> None:
        super().__init__(
            name="ccnv",
            anchor="ccnv",
            href="https://github.com/matthdsm/ccnv",
            info="Copy-number analysis for whole-genome sequencing.",
            doi="10.5281/zenodo.24390872",
            license="GNU Affero General Public License v3.0",
            license_url="https://github.com/matthdsm/ccnv/blob/master/LICENSE.md",
        )

        n_extract = parse_ccnv_extract(self)
        if n_extract > 0:
            log.info(f"Found {n_extract} ccnv extract reports")

        n_predict = parse_ccnv_predict(self)
        if n_predict > 0:
            log.info(f"Found {n_predict} ccnv predict reports")

        n_ref_gc = parse_ccnv_ref_gc(self)
        if n_ref_gc > 0:
            log.info(f"Found {n_ref_gc} ccnv ref-gc reports")

        n_reference = parse_ccnv_reference(self)
        if n_reference > 0:
            log.info(f"Found {n_reference} ccnv reference reports")

        if n_extract + n_predict + n_ref_gc + n_reference == 0:
            raise ModuleNoSamplesFound
