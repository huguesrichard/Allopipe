process EXTRACT_SAMPLE {
	label 'allopipe'
	tag "$sampleId"
	publishDir "${outputDir}/runs/${runName}/vcf_indiv", mode: 'copy', overwrite: true

	input:
	tuple val(sampleId), path(multiVcf)
	val   runName
	val   outputDir

	output:
	tuple val(sampleId), path("${sampleId}.vcf.gz"), path("${sampleId}.vcf.gz.tbi"), emit: sample_vcf

	script:
	"""
	bcftools view \
		--samples ${sampleId} \
		${multiVcf} \
	| bcftools view \
		-e 'GT="mis"' \
		-O z \
		-o ${sampleId}.vcf.gz

	bcftools index --tbi ${sampleId}.vcf.gz
	"""
}
