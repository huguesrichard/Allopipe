process NORMALIZE_COHORT {
	label 'allopipe'
	tag {
		def pairCount = runDirs instanceof Collection ? runDirs.size() : 1
		params.mode == 'cohort' ? "${pairCount} PAIR${pairCount == 1 ? '' : 'S'}" : null
	}
	publishDir "${outputDir}", mode: 'copy', overwrite: true

	input:
	path runDirs, stageAs: "pair_runs/??/*"
	path extractedVcfs, stageAs: "runs/${params.run_name}/vcf_indiv/*"
	path annotatedVcfs, stageAs: "runs/${params.run_name}/vcf_vep/*", arity: '0..*'
	path filteredVcfs, stageAs: "runs/${params.run_name}/vcf_vep/*", arity: '0..*'
	val  runName
	val  outputDir

	output:
	path "runs/${runName}", emit: results_dir

	script:
	"""
	allopipe_src_dir=${projectDir}/src
	python \${allopipe_src_dir}/tools/normalize_cohort.py \
		--run-name ${runName} \
		--output-dir ./ \
		--run-dir pair_runs/*/*
	"""
}
