#!/usr/bin/env nextflow

nextflow.enable.dsl=2

def getNested
getNested = { Map root, List<String> keys ->
  def cur = root
  for (String k : keys) {
    if (!(cur instanceof Map) || !cur.containsKey(k)) {
      return null
    }
    cur = cur[k]
  }
  return cur
}

def getParam = { String flatKey, List<String> nestedKeys = [] ->
  def flatVal = params.containsKey(flatKey) ? params[flatKey] : null
  if (flatVal != null) {
    return flatVal
  }
  if (nestedKeys && !nestedKeys.isEmpty()) {
    return getNested(params as Map, nestedKeys)
  }
  return null
}

final RUN_ID = getParam('run_id', ['run', 'run_id'])
final PROJECT_ID = getParam('project_id', ['run', 'project_id'])
final SEED = getParam('seed', ['run', 'seed'])
final OUTDIR = getParam('outdir', ['paths', 'outdir'])
final SAMPLE_SHEET = getParam('sample_sheet', ['paths', 'sample_sheet'])
final SALMON_INDEX = getParam('salmon_index', ['references', 'salmon_index'])
final TX2GENE = getParam('tx2gene', ['references', 'tx2gene'])
final DE_METHOD = getParam('de_method', ['analysis', 'de_method']) ?: 'DESeq2'
final CONTRAST = getParam('contrast', ['analysis', 'contrast']) ?: ['treated', 'control']

if (!RUN_ID)       error "Missing required param: run_id or run.run_id"
if (SEED == null)  error "Missing required param: seed or run.seed"
if (!OUTDIR)       error "Missing required param: outdir or paths.outdir"
if (!SAMPLE_SHEET) error "Missing required param: sample_sheet or paths.sample_sheet"
if (!SALMON_INDEX) error "Missing required param: salmon_index or references.salmon_index"
if (!TX2GENE)      error "Missing required param: tx2gene or references.tx2gene"

final OUTDIR_PATH = new File(OUTDIR)
final RUN_DIR_NAME = OUTDIR_PATH.getParentFile()?.getName()
final EFFECTIVE_PROJECT_ID = PROJECT_ID ?: RUN_DIR_NAME ?: 'unknown_project'

process FQ_VALIDATE {
  tag { sample_id }

  input:
  tuple val(sample_id), val(condition), val(replicate), path(fq1), path(fq2)

  output:
  tuple val(sample_id), val(condition), val(replicate), path(fq1), path(fq2)

  script:
  """
  test -s ${fq1}
  test -s ${fq2}
  """
}

process REF_VALIDATE {
  input:
  path salmon_index
  path tx2gene

  output:
  tuple path(salmon_index), path(tx2gene)

  script:
  """
  test -e ${salmon_index}
  test -s ${tx2gene}
  """
}

process QC_FASTQC {
  tag { sample_id }
  publishDir "${OUTDIR}/qc/fastqc", mode: 'copy'

  input:
  tuple val(sample_id), val(condition), val(replicate), path(fq1), path(fq2)

  output:
  tuple val(sample_id), path("${sample_id}_R1_fastqc.zip"), path("${sample_id}_R2_fastqc.zip")

  script:
  """
  fastqc --threads ${task.cpus} --outdir . ${fq1} ${fq2}

  in1=\$(basename "${fq1}")
  in2=\$(basename "${fq2}")
  in1=\${in1%.gz}; in1=\${in1%.fastq}; in1=\${in1%.fq}
  in2=\${in2%.gz}; in2=\${in2%.fastq}; in2=\${in2%.fq}

  mv "\${in1}_fastqc.zip" ${sample_id}_R1_fastqc.zip
  mv "\${in2}_fastqc.zip" ${sample_id}_R2_fastqc.zip
  """
}

process QC_MULTIQC {
  publishDir "${OUTDIR}/qc/multiqc", mode: 'copy'
  publishDir "${OUTDIR}/qc", mode: 'copy', pattern: 'qc_metrics.tsv'

  input:
  path fastqc_archives

  output:
  path 'multiqc_report.html'
  path 'multiqc_data'
  path 'qc_metrics.tsv'

  script:
  """
  multiqc . --force --filename multiqc_report.html --outdir .

  if [ -d multiqc_data ]; then
    data_dir=multiqc_data
  elif [ -d multiqc_report_data ]; then
    data_dir=multiqc_report_data
    cp -r multiqc_report_data multiqc_data
  else
    echo "MultiQC data directory not found" >&2
    exit 1
  fi

  mkdir -p _qc_root/qc/multiqc
  cp -r "\$data_dir" _qc_root/qc/multiqc/multiqc_data
  python3 ${projectDir}/scripts/qc_metrics_from_multiqc.py --outdir _qc_root
  cp _qc_root/qc/qc_metrics.tsv qc_metrics.tsv
  """
}

process QUANT_SALMON {
  tag { sample_id }
  publishDir "${OUTDIR}/quant", mode: 'copy'

  input:
  tuple val(sample_id), val(condition), val(replicate), path(fq1), path(fq2)

  output:
  tuple val(sample_id), path("${sample_id}")

  script:
  """
  mkdir -p ${sample_id}

  echo "salmon index: ${SALMON_INDEX}" > ${sample_id}/salmon_cmd.txt
  echo "threads: ${task.cpus}" >> ${sample_id}/salmon_cmd.txt
  echo "libtype: A" >> ${sample_id}/salmon_cmd.txt
  echo "fq1: ${fq1}" >> ${sample_id}/salmon_cmd.txt
  echo "fq2: ${fq2}" >> ${sample_id}/salmon_cmd.txt
  echo "cmd: salmon quant -i ${SALMON_INDEX} -l A -1 ${fq1} -2 ${fq2} -p ${task.cpus} --validateMappings -o ${sample_id}" >> ${sample_id}/salmon_cmd.txt

  salmon quant \\
    -i ${SALMON_INDEX} \\
    -l A \\
    -1 ${fq1} \\
    -2 ${fq2} \\
    -p ${task.cpus} \\
    --validateMappings \\
    -o ${sample_id}

  test -s ${sample_id}/quant.sf
  """
}

process QUANT_MERGE_GENE_COUNTS {
  publishDir "${OUTDIR}/matrices", mode: 'copy'

  input:
  tuple val(dummy), path(quant_dirs, stageAs: 'quant/*')
  path tx2gene
  path sample_sheet

  output:
  path 'gene_counts.tsv'

  script:
  """
  python ${projectDir}/scripts/merge_salmon.py \\
    --outdir . \\
    --tx2gene ${tx2gene} \\
    --sample_sheet ${sample_sheet}
  cp matrices/gene_counts.tsv gene_counts.tsv
  """
}

process QUANT_MERGE_GENE_TPM {
  publishDir "${OUTDIR}/matrices", mode: 'copy'

  input:
  tuple val(dummy), path(quant_dirs, stageAs: 'quant/*')
  path tx2gene
  path sample_sheet

  output:
  path 'gene_tpm.tsv'

  script:
  """
  python ${projectDir}/scripts/merge_salmon.py \\
    --outdir . \\
    --tx2gene ${tx2gene} \\
    --sample_sheet ${sample_sheet}
  cp matrices/gene_tpm.tsv gene_tpm.tsv
  """
}

process EXP_TXIMPORT {
  publishDir "${OUTDIR}/downstream/tximport", mode: 'copy'

  input:
  path counts
  path tpm

  output:
  path 'txi.rds'
  path 'tximport_summary.tsv'

  script:
  def contrastArg = (CONTRAST instanceof List) ? CONTRAST.join(',') : CONTRAST.toString()
  """
  Rscript ${projectDir}/scripts/tximport.R \\
    --outdir '${OUTDIR}' \\
    --sample_sheet '${SAMPLE_SHEET}' \\
    --tx2gene '${TX2GENE}' \\
    --de_method '${DE_METHOD}' \\
    --contrast '${contrastArg}' \\
    --run_id '${RUN_ID}' \\
    --seed '${SEED}' \\
    --out-rds txi.rds \\
    --out-summary tximport_summary.tsv
  """
}

process EXP_DE {
  publishDir "${OUTDIR}/downstream/de", mode: 'copy'

  input:
  path tximport_rds
  path sample_sheet

  output:
  path 'de_results.tsv'
  path 'de_summary.tsv'

  script:
  def contrastArg = (CONTRAST instanceof List) ? CONTRAST.join(',') : CONTRAST.toString()
  """
  Rscript ${projectDir}/scripts/de.R \\
    --outdir '${OUTDIR}' \\
    --sample_sheet ${sample_sheet} \\
    --input ${tximport_rds} \\
    --method '${DE_METHOD}' \\
    --contrast '${contrastArg}' \\
    --run_id '${RUN_ID}' \\
    --seed '${SEED}' \\
    --output de_results.tsv \\
    --summary de_summary.tsv
  """
}

process META_VERSIONS {
  publishDir "${OUTDIR}/versions", mode: 'copy'

  output:
  path 'versions.txt'

  script:
  def nxfVersion = workflow.nextflow.version
  """
  cat > versions.txt <<'TXT'
project_id: ${EFFECTIVE_PROJECT_ID}
run_id: ${RUN_ID}
nextflow: ${nxfVersion}
salmon: \$(salmon --version 2>/dev/null | head -n 1 | sed 's/^ *//' || echo 'unknown')
R: \$(R --version 2>/dev/null | head -n 1 | sed 's/^ *//' || echo 'unknown')
TXT
  """
}

process META_RUN_SEED {
  publishDir "${OUTDIR}/versions", mode: 'copy'

  input:
  val seed

  output:
  path 'seed.txt'

  script:
  """
  echo ${seed} > seed.txt
  """
}

workflow {
  Channel
    .fromPath(SAMPLE_SHEET, checkIfExists: true)
    .splitCsv(header: true, sep: '\t')
    .map { row ->
      ['id', 'condition', 'replicate', 'fastq_1', 'fastq_2'].each { key ->
        if (!row[key] || row[key].toString().trim() == '') {
          error "sample_sheet missing required non-empty field '${key}' in row: ${row}"
        }
      }
      tuple(
        row.id.toString(),
        row.condition.toString(),
        row.replicate.toString(),
        file(row.fastq_1.toString()),
        file(row.fastq_2.toString())
      )
    }
    .set { ch_samples }

  ch_ref_index = Channel.fromPath(SALMON_INDEX, checkIfExists: true, type: 'dir')
  ch_ref_tx2gene = Channel.fromPath(TX2GENE, checkIfExists: true, type: 'file')
  REF_VALIDATE(ch_ref_index, ch_ref_tx2gene)

  samples_valid = FQ_VALIDATE(ch_samples)
  samples_valid_for_qc = samples_valid.map { it }
  samples_valid_for_quant = samples_valid.map { it }

  fastqc_pairs = QC_FASTQC(samples_valid_for_qc)
  fastqc_archives = fastqc_pairs
    .map { sid, r1, r2 -> [r1, r2] }
    .flatten()
    .collect()
  QC_MULTIQC(fastqc_archives)

  quant_pairs = QUANT_SALMON(samples_valid_for_quant)
  quant_dirs = quant_pairs.map { sid, qdir -> qdir }.collect()

  counts_input = quant_dirs.map { dirs -> tuple('all', dirs) }
  tpm_input = quant_dirs.map { dirs -> tuple('all', dirs) }

  tx2gene_for_counts = Channel.fromPath(TX2GENE, checkIfExists: true, type: 'file')
  tx2gene_for_tpm = Channel.fromPath(TX2GENE, checkIfExists: true, type: 'file')
  sample_sheet_for_counts = Channel.fromPath(SAMPLE_SHEET, checkIfExists: true, type: 'file')
  sample_sheet_for_tpm = Channel.fromPath(SAMPLE_SHEET, checkIfExists: true, type: 'file')

  counts = QUANT_MERGE_GENE_COUNTS(counts_input, tx2gene_for_counts, sample_sheet_for_counts)
  tpm = QUANT_MERGE_GENE_TPM(tpm_input, tx2gene_for_tpm, sample_sheet_for_tpm)

  tximport = EXP_TXIMPORT(counts, tpm)
  tximport_rds = tximport[0]
  sample_sheet_for_de = Channel.fromPath(SAMPLE_SHEET, checkIfExists: true, type: 'file')
  EXP_DE(tximport_rds, sample_sheet_for_de)

  META_RUN_SEED(SEED)
  META_VERSIONS()
}
