# ivtFOODIE Kd fitting

Start with the Snakemake workflow and sample-sheet instructions in [English](docs/README.md) or [中文](docs/README_CN.md). [Input and output notes](docs/INPUT_OUTPUT.md) describe the expected ratio, concentration and motif files. Set the reference FASTA, sample ratio inputs, output and cluster paths in the selected configuration. For the running Kd helper, pass a reference FASTA index or chromosome sizes file as the first argument to the shell script.

This subproject implements the ivtFOODIE Kd-fitting workflow, including the conversion quality-control rule. Mapping ratio outputs are the inputs to this workflow.
