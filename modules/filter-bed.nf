process FILTER_BED {
	label 'allopipe'
	tag "$sampleId"
	publishDir "${outputDir}/runs/${runName}/vcf_vep", mode: 'copy', overwrite: true,
		saveAs: { filename -> params.mode == 'pair' ? "${sampleId}_${filename}" : filename }

	input:
	tuple val(sampleId), path(sampleFile)
	path bedFile
	val runName
	val outputDir

	output:
	tuple val(sampleId), path("${sampleFile.simpleName}_bed.vcf.gz"), emit: filtered_vcf
	path "${sampleFile.simpleName}_bed.vcf.gz.tbi", emit: index

	script:
	"""
	bcftools view --targets-file "${bedFile}" --targets-overlap 1 \\
		-O z -o "${sampleFile.simpleName}_bed.vcf.gz" "${sampleFile}"
	bcftools index --tbi "${sampleFile.simpleName}_bed.vcf.gz"
	"""
}
