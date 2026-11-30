process VEP_ANNOTATION {
	label 'allopipe'
	tag { params.mode == 'cohort' ? sampleId : "${sampleId.toUpperCase()}: ${sampleFile.simpleName}" }
	stageInMode 'copy'
	container "ensemblorg/ensembl-vep:${params.vep_version}"
	publishDir "${outputDir}/runs/${runName}/vcf_vep", mode: 'copy', overwrite: true

	input:
	tuple val(sampleId), path(sampleFile), path(frameshiftPluginPath), val(vepAssembly)
	val   runName
	val   outputDir
	
    output:
    tuple val(sampleId), path("${sampleFile.simpleName}_VEP.vcf.gz"), emit: annotated_vcf
	path "${sampleFile.simpleName}_VEP.vcf.gz_summary.html", emit: report
	
	script:
	def frameshiftPlugin = params.frameshift ? '--plugin Frameshift' : ''
	def frameshiftPluginDir = ''
	if (params.frameshift && params.frameshift_plugin_path) {
		def dirPlugins = frameshiftPluginPath.getName().endsWith('.pm') ? '.' : frameshiftPluginPath
		frameshiftPluginDir = "--dir_plugins ${dirPlugins}"
	}
	"""
	vep \
		-i ${sampleFile} \
		-o ${sampleFile.simpleName}_VEP.vcf.gz \
		--vcf \
		--fork 4 \
		--cache \
		--offline \
		--compress_output gzip \
		--force_overwrite \
		--assembly ${vepAssembly} \
		--af_gnomade \
		--coding_only \
		--pick_allele \
		--use_given_ref	\
		${frameshiftPlugin} \
		${frameshiftPluginDir} \
		--dir_cache ${params.vep_cache}
	"""
}
