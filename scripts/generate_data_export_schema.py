#!/usr/bin/env python
"""
Write the JSON Schema for one line of multiqc.jsonl to multiqc/schemas/multiqc-json-v2.json.
"""

import json
import sys
from pathlib import Path

# Prefer the repo's source tree over any installed `multiqc` in site-packages
sys.path.insert(0, str(Path(__file__).parent.parent))

from multiqc.core.data_export import json_schema

SCHEMA_FILE = Path(__file__).parent.parent / "multiqc" / "schemas" / "multiqc-json-v2.json"


if __name__ == "__main__":
    # 2-space indent matches Prettier's default so the file survives the commit hook
    SCHEMA_FILE.write_text(json.dumps(json_schema(), indent=2) + "\n")
    print(f"Generated schema file: {SCHEMA_FILE}")
