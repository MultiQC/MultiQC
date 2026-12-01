import logging

from multiqc.base_module import BaseMultiqcModule, ModuleNoSamplesFound

from .predict import parse_ccnv_predict
from .reference import parse_ccnv_reference

log = logging.getLogger(__name__)


class MultiqcModule(BaseMultiqcModule):
    """
    [ccnv](https://github.com/matthdsm/ccnv) performs copy-number analysis for whole-genome
    sequencing across germline and prenatal (NIPT/cfDNA) workflows. Full documentation is
    available at [matthdsm.github.io/ccnv](https://matthdsm.github.io/ccnv/).

    This module parses the structured QC JSON files written by:

    - `ccnv predict` (`<prefix>_qc.json`, schema version `2.0.0`): read filtering drops, bin
      usability, genomic inflation (`lambda_gc`), CNV gain/loss/discordant segment counts,
      pre-analytical fragmentomics metrics and warnings, and prenatal fetal fraction estimators,
      sex chromosome aneuploidy (SCA), twin classification, segment origin breakdown, and limits
      of detection.
    - `ccnv reference` and `ccnv ref-qc` (`<prefix>_qc.json`): overall and per-branch usability
      verdicts (`PASS`, `WARN`, `FAIL`), bin masking and prototype distance dispersion, cohort
      sex composition, sex-inference signal fractions, and prenatal reference calibration metrics.

    #### Generating compatible output

    ```bash
    # Build a cohort or flat FASTA reference (writes <prefix>.ccnv and <prefix>_qc.json)
    ccnv reference --samplesheet cohort.yaml --prefix ref_hg38 --mode germline
    ccnv reference --fasta genome.fa --prefix flat_ref --bin-size 100000

    # Re-evaluate QC on an existing reference (writes <prefix>_qc.json)
    ccnv ref-qc ref_hg38.ccnv --prefix ref_hg38

    # Call CNVs on a sample (writes <prefix>_qc.json alongside BED/VCF/HTML outputs)
    ccnv predict sample.bam ref_hg38.ccnv --prefix sample1 --mode germline
    ccnv predict sample.bam ref_prenatal.ccnv --prefix sample1 --mode prenatal
    ```

    #### Report layout

    Per-sample `ccnv predict` metrics are added to the General Statistics table, while
    `ccnv reference` and `ccnv ref-qc` outputs appear in dedicated reference sections so
    reference models do not mix with sample rows when both are present in the same run.
    """

    def __init__(self) -> None:
        super().__init__(
            name="ccnv",
            anchor="ccnv",
            href="https://github.com/matthdsm/ccnv",
            info="Copy-number analysis for whole-genome sequencing.",
            doi=None,  # No publication DOI yet
            license="GNU Affero General Public License v3.0",
            license_url="https://github.com/matthdsm/ccnv/blob/master/LICENSE.md",
        )

        n_predict = parse_ccnv_predict(self)
        if n_predict > 0:
            log.info(f"Found {n_predict} ccnv predict reports")

        n_reference = parse_ccnv_reference(self)
        if n_reference > 0:
            log.info(f"Found {n_reference} ccnv reference reports")

        if n_predict + n_reference == 0:
            raise ModuleNoSamplesFound
