process PREPARE_ENSEMBL {
	label 'allopipe'
	container null
	cache false
	tag { "${assembly}, Ensembl ${release}" }
	debug true

	input:
	val assembly
	val release
	val referenceDir
	val vepVersion
	val inputVcfs
	val argumentsReady

	output:
	path 'ensembl.ready', emit: ready

	script:
	def quote = { value -> "'" + value.toString().replace("'", "'\"'\"'") + "'" }
	def versionArg = vepVersion ? "--vep-version ${quote(vepVersion)}" : ''
	def vcfArgs = inputVcfs.collect { path -> "--vcf ${quote(path)}" }.join(' ')
	"""
	python ${quote("${projectDir}/src/tools/prepare_ensembl.py")} \\
		--assembly ${quote(assembly)} --release ${quote(release)} \\
		--directory ${quote(referenceDir)} ${versionArg} ${vcfArgs} 2>&1
	touch ensembl.ready
	"""
}
