process ALLO_AFFINITY {
	label 'allopipe'
	tag { params.mode == 'cohort' ? pairId.replaceFirst(/^P/, 'PAIR ') : "PAIR: ${donorInput.simpleName} | ${recipientInput.simpleName}" }
	publishDir "${outputDir}", mode: 'copy', overwrite: true, saveAs: { filename ->
		filename.startsWith('publish/') ? filename.substring('publish/'.length()) : null
	}

	input:
	tuple val(pairId), path(donorInput), path(recipientInput), val(hlaTyping), val(runName), path(alloCountResults)
	val   ensemblPath
	val   alloAffinityOpts
	val   outputDir

	output:
	tuple val(pairId), val(runName), path("runs/${runName}"), emit: results_dir
	path "publish/**"
	
	script:
	"""
	mkdir -p runs/${runName}
	cp -a ${alloCountResults}/. runs/${runName}/

	allopipe_src_dir=${projectDir}/src
	python \${allopipe_src_dir}/aams_pipeline.py \
		-n ${runName} \
		-p ${pairId} \
		-d "${ensemblPath}" \
		-a ${hlaTyping} \
		${alloAffinityOpts} \
		-o ./

	# Hard-link mirror for file-by-file publishing without replacing the existing run tree
	mkdir -p publish
	cp -al runs publish/
	"""
}
