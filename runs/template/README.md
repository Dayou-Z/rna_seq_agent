# Run Template

1. Copy this folder to a new run folder under `runs/`.
2. Use your chosen run folder name (user-defined).
3. In `manifest.yaml` set:
   - `run.run_id` to this run label
   - `run.project_id` to the run folder name
   - `paths.outdir` and `paths.sample_sheet` to this run folder
4. In `sample_sheet.tsv`, point `fastq_1/fastq_2` to files under `input_data/<dataset_or_project>/fastq/`.
5. Run:
   - `nextflow run main.nf -profile local -params-file runs/<run_folder>/manifest.yaml`
