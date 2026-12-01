"""Compatibility entry point for the R implementation of the integration lineage plot."""
import argparse
import subprocess

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--refresh-data", action="store_true")
if parser.parse_args().refresh_data:
    subprocess.run(["Rscript", "script/data_integration_inputs.R"], check=True)
subprocess.run(["Rscript", "script/data_integration_lineage_auc.R"], check=True)
