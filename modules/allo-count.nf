process ALLO_COUNT {
	label 'allopipe'
	tag { params.mode == 'cohort' ? pairId.replaceFirst(/^P/, 'PAIR ') : "PAIR: ${donorInput.simpleName} | ${recipientInput.simpleName}" }
	publishDir "${outputDir}", mode: 'copy', overwrite: true, saveAs: { filename ->
		filename.startsWith('publish/') ? filename.substring('publish/'.length()) : null
	}

	input:
	tuple val(pairId), path(donorInput), path(recipientInput)
	val   runName
	val   orientation
	val   imputation
	val   frameshift
	val   alloCountOpts
	val   outputDir
	val   nextflowCommandBase64
	val   latestVersion

	output:
	tuple val(pairId),	val(runName), path("runs/${runName}"), emit: results_dir
	path "publish/**"
	
	script:
	"""
	allopipe_src_dir=${projectDir}/src
	export ALLOPIPE_PUBLISHED_OUTPUT_DIR=${outputDir}
	export ALLOPIPE_NEXTFLOW_COMMAND_BASE64=${nextflowCommandBase64}
	export ALLOPIPE_LATEST_VERSION='${latestVersion}'
	
	python \${allopipe_src_dir}/ams_pipeline.py \
		-n ${runName} \
		${donorInput} \
		${recipientInput} \
		${orientation} \
		${imputation} \
		${frameshift ? '--frameshift' : ''} \
		--pair ${pairId} \
		${alloCountOpts} \
		--mode ${params.mode} \
		-o ./

	# Hard-link mirror for file-by-file publishing without replacing the existing run tree
	mkdir -p publish
	cp -al runs publish/
	"""
}
