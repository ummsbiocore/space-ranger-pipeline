$HOSTNAME = ""
params.outdir = 'results'  


if (!params.reference_genome){params.reference_genome = ""} 
if (!params.probe_set){params.probe_set = ""} 
if (!params.default_assay){params.default_assay = ""} 
if (!params.npcs){params.npcs = ""} 
if (!params.normalization_method){params.normalization_method = ""} 
if (!params.samplesheet){params.samplesheet = ""} 

g_8_0_g_3 = file(params.reference_genome, type: 'any')
g_9_2_g_3 = file(params.probe_set, type: 'any')
Channel.value(params.default_assay).set{g_40_1_g_33}
(g_40_3_g_35) = [g_40_1_g_33]
Channel.value(params.npcs).set{g_42_1_g_35}
(g_42_2_g_33) = [g_42_1_g_35]
Channel.value(params.normalization_method).set{g_43_2_g_35}
(g_43_3_g_33) = [g_43_2_g_35]
if (params.samplesheet){
   Channel.fromPath(params.samplesheet, type: 'any').map{ file -> tuple(file.baseName, file) }.set{g_44_1_g_3}
} else {
	g_44_1_g_3 = Channel.empty()
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 30
    $MEMORY = 120
}
//* platform
//* platform
//* autofill

process Space_Ranger {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${sample_id}.tar.gz$/) "space_ranger_output_tarball/$filename"}
input:
 path reference_genome
 tuple val(sample_id), file(fastq_1), file(fastq_2), file(target_cytassist_img), file(target_microscope_image)
 path probe_set

output:
 tuple val(sample_id), file("${sample_id}.tar.gz")  ,emit:g_3_space_ranger_out_targz00_g_31 
 path "microscope.brightfield_image.tif" ,optional:true  ,emit:g_3_tiff_file11 

disk 1500.GB 
container "quay.io/viascientific/spaceranger:3.1.2"


script:

in_cyt_assist = target_cytassist_img.toString().replaceFirst(/\.gz$/, '')

in_microscope_img = ""
in_pregz_microscope_img = ""

if (target_microscope_image && target_microscope_image.exists() && target_microscope_image.size() > 0) {
	in_pregz_microscope_img = target_microscope_image.toString()
    in_microscope_img = target_microscope_image.toString().replaceFirst(/\.gz$/, '')
} else {
    println "No valid microscope image provided or the file is empty."
}


println "FASTQ 1: $fastq_1\nFASTQ 2: $fastq_2"
println "CytAssist Image: $in_cyt_assist\nMicroscope image: $in_microscope_img"
mvReads = "mv $fastq_1 $fastq_2 READS/"

localmem = task.memory.toGiga().intValue()
localcores = task.cpus - 2

"""
echo "=======Prepare Reads======="
# The following naming for FASTQ files is expected {sample_id}_S1_L00[Lane Number]_[Read Type]_001.fastq.gz

mkdir READS
$mvReads

ls -l READS

echo "=======Variables======="
echo "Sample name: $sample_id"

echo "Spaceranger count requested cores: $localcores"
echo "Spaceranger count requested memory: $localmem"

echo "=======Extract Cytassist archive======="

if [[ "$target_cytassist_img" == *.gz ]]; then
    echo "Gunzip CytAssist image"
    gunzip -c "$target_cytassist_img" > "$in_cyt_assist"
fi

echo "=======Microscope Image handling======="

if [[ "$in_pregz_microscope_img" == *.gz ]]; then
    echo "Gunzip Microscope image"
    gunzip -c "$in_pregz_microscope_img" > "${in_microscope_img}"
fi

if [ -f "$in_microscope_img" ]; then
	echo "Microscope image provided"
    export microscope_cmd="--image ${in_microscope_img}"
else
	echo "No microscope image provided"
    export microscope_cmd=""
fi

echo "=======Preparing reference======="
echo "Reference: $reference_genome"
mkdir REF
tar -C REF/ --strip-components=1 -xzf $reference_genome

echo "=======Running Spaceranger======="
spaceranger count \
    --id="${sample_id}" \
    --sample="$sample_id" \
	--transcriptome="REF" \
	--fastqs="READS" \
	--probe-set="$probe_set" \
	--cytaimage="$in_cyt_assist" \
	--localcores="$localcores"\
	--localmem="$localmem" \
	--disable-ui \
	--create-bam=false \$microscope_cmd

echo "=======Processing Spaceranger outputs======="
tar --no-same-owner -zcf ${sample_id}.tar.gz ${sample_id}

if [ -f "$in_microscope_img" ]; then
	mv "${in_microscope_img}" "microscope.brightfield_image.tif"
fi
"""

}

// Defaults requirements from: https://www.10xgenomics.com/support/software/space-ranger/downloads/space-ranger-system-requirements
// TODO: Set requirements to: 32 cores and 128 memory
//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 8
    $MEMORY = 20
}
//* platform
//* platform
//* autofill

process Space_Ranger_Adapter {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_web_summary.html$/) "Web_Summary/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}_metrics_summary.csv$/) "Summary_Metrics/$filename"}
input:
 tuple val(name), path(in_targz)

output:
 path "${name}_cloupe.cloupe"  ,emit:g_31_cloupe00 
 tuple val(name), file("${name}_feature_slice.h5")  ,emit:g_31_h5_file11 
 path "${name}_web_summary.html"  ,emit:g_31_outputFileHTML22 
 path "${name}_metrics_summary.csv"  ,emit:g_31_outFileTSV33 
 tuple val(name), file("${name}_spatial")  ,emit:g_31_outputDir44 
 tuple val(name), file("${name}_molecule_info.h5")  ,emit:g_31_h5_file55 
 tuple val(name), file("${name}_filtered_feature_bc_matrix.h5")  ,emit:g_31_h5_file66 
 tuple val(name), file("${name}_raw_feature_bc_matrix.h5")  ,emit:g_31_h5_file77 
 path "${name}_outs"  ,emit:g_31_outputDir88 

container "quay.io/viascientific/spaceranger:3.1.2"

script:

sample_name = name
"""
echo "=======Prepare Outputs======="
echo "Sample Name: $sample_name"

mkdir $sample_name
tar -C $sample_name --strip-components=1 -xzf $in_targz


ls -l $sample_name
echo "Sample output dir" && ls -l ${sample_name}/outs

echo "=======Processing Spaceranger outputs======="
mv ${sample_name}/outs ${name}_outs
rm -rf ${sample_name}

# Metrics
cp ${name}_outs/web_summary.html ${name}_web_summary.html
cp ${name}_outs/metrics_summary.csv "${name}_metrics_summary.csv"

cp ${name}_outs/molecule_info.h5 ${name}_molecule_info.h5

# Moving Standard resolution 008um h5 files
cp ${name}_outs/binned_outputs/square_008um/filtered_feature_bc_matrix.h5 ${name}_filtered_feature_bc_matrix.h5
cp ${name}_outs/binned_outputs/square_008um/raw_feature_bc_matrix.h5 ${name}_raw_feature_bc_matrix.h5

# Visium HD special h5 file for 2um processing: https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/outputs/space-ranger-feature-slice-h5
cp ${name}_outs/feature_slice.h5 ${name}_feature_slice.h5

# Spatial outputs
cp -r ${name}_outs/spatial ${name}_spatial

# Cloupe 8um data
cp ${name}_outs/binned_outputs/square_008um/cloupe.cloupe ${name}_cloupe.cloupe

"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 4
    $MEMORY = 32
}
//* platform
//* platform
//* autofill

process SpatialSeuratAnalysis {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${sample_id}_seurat$/) "sample_seurat_directory/$filename"}
input:
 tuple val(sample_id), file(in_spaceranger_outs)
 val bin_size
 val npcs
 val normalization_method

output:
 path "${sample_id}_seurat"  ,emit:g_33_directory00 
 path "${sample_id}_seurat/${sample_id}_processed.rds"  ,emit:g_33_rdsFile10_g_35 

container "quay.io/viascientific/spatial-seurat:5.2.0"


script:

sample_outdir = sample_id + "_seurat"
spaceranger_sample_out = sample_id + "_outs"

var_features = params.SpatialSeuratAnalysis.var_features

"""
mkdir ${sample_id}
tar -C ${sample_id} --strip-components=1 -xzf $in_spaceranger_outs

mv ${sample_id}/outs ${spaceranger_sample_out}

echo "Sample ID: $sample_id"

mkdir -p ${sample_outdir}

echo "listing current directory: \$(ls -l .)"
echo "Turning on Set +x"

set +x

render-sample-anlys.R \
  -x \$(which sample-anlys.Rmd) \
  -i "\$(readlink -f ${spaceranger_sample_out})" \
  -s "${sample_id}" \
  -b "${bin_size}" \
  -o "\$(readlink -f ${sample_outdir})" \
  --detected_genes_low_threshold=0.01 \
  --detected_genes_high_threshold=0.99 \
  --umi_count_low_threshold=0.01 \
  --umi_count_high_threshold=0.99 \
  --ribosomal_contents_threshold=25 \
  --mitochondrial_contents_threshold=50 \
  --norm_method=${normalization_method} \
  --varFeatures=${var_features} \
  --remove_mito_genes=FALSE \
  --remove_ribo_genes=FALSE \
  --npcs=${npcs}

"""

}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 6
    $MEMORY = 128
}
//* platform
//* platform
//* autofill

process IntegrateSeurats {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /integration_result\/integrated.rds$/) "integrated_seurat/$filename"}
input:
 path in_seurats
 val npcs
 val normalization_method
 val target_assay

output:
 path "integration_result/integrated.rds"  ,emit:g_35_rdsFile00_g_45 
 path "integration_result/integration_analysis.html"  ,emit:g_35_outputFileHTML11 

container "quay.io/viascientific/spatial-seurat:5.2.0"

when:
(params.integrate_samples && (params.integrate_samples == "yes")) || !params.integrate_samples


script:

output_dir = "integration_result"
"""
mkdir -p ${output_dir}

# Resolve absolute paths using realpath
RDS_PATHS=\$(printf "%s," \$(realpath ${in_seurats})) 
RDS_PATHS=\${RDS_PATHS%,}  # Remove trailing comma

echo "Resolved RDS files: \$RDS_PATHS"

echo "listing current directory: \$(ls -l .)"

render-integrated-anlys.R \
-r "\$RDS_PATHS" \
-t "${target_assay}" \
-n "${normalization_method}" \
-p "${npcs}" \
-i \$(which integrated-anlys-visiumhd.Rmd) \
-o "\$(readlink -f ${output_dir})"

"""
}

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 1
    $MEMORY = 60
}
//* platform
//* platform
//* autofill

process Create_h5ad {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /.*.h5ad$/) "IntegratedH5ad/$filename"}
input:
 path seurat_obj

output:
 path "*.h5ad"  ,emit:g_45_h5ad_file00 

container "quay.io/kyle92/spatial-seurat:5.4.0"

script:
seu_name = seurat_obj.baseName.minus(".rds") // More robust string manipulation
h5seurat_filename = "${seu_name}.h5Seurat"
h5ad_output_filename = "${seu_name}.h5ad"

"""
#!/usr/bin/env Rscript

# R Libraries
library(Seurat)
library(SeuratDisk)
library(glue)

seurat_obj <- readRDS("${seurat_obj}")

# Convert factors to characters for HDF5 export consistency
for (var in colnames(seurat_obj@meta.data)) {
  if (is.factor(seurat_obj@meta.data[,var])) {
    message(glue("Converting factor column '{var}' to character."))
    seurat_obj@meta.data[,var]=as.character(seurat_obj@meta.data[,var])
  }
}

# Save h5Seurat file
# ADDED: save.layer.data = TRUE is critical for Seurat V5 objects
message(glue("Saving Seurat object to H5Seurat: ${h5seurat_filename}"))
SaveH5Seurat(seurat_obj, filename = "${h5seurat_filename}", save.layer.data = TRUE)

# --- Execute the Python conversion script ---
message(glue("Executing Python conversion script 'h5seurat_to_h5ad_converter.py'"))
system("h5seurat_to_h5ad_converter.py ${h5seurat_filename} ${h5ad_output_filename}")

"""

}


workflow {


Space_Ranger(g_8_0_g_3,g_44_1_g_3.map{i-> return i[1]}.splitCsv(header: true, sep: '\t').map { line -> tuple(line.sample_name, file(line.fastq_1), file(line.fastq_2), file(line.cyt_assist_image), line.microscope_image?.trim()?file(line.microscope_image):null )},g_9_2_g_3)
g_3_space_ranger_out_targz00_g_31 = Space_Ranger.out.g_3_space_ranger_out_targz00_g_31
(g_3_space_ranger_out_targz00_g_33) = [g_3_space_ranger_out_targz00_g_31]
g_3_tiff_file11 = Space_Ranger.out.g_3_tiff_file11


Space_Ranger_Adapter(g_3_space_ranger_out_targz00_g_31)
g_31_cloupe00 = Space_Ranger_Adapter.out.g_31_cloupe00
g_31_h5_file11 = Space_Ranger_Adapter.out.g_31_h5_file11
g_31_outputFileHTML22 = Space_Ranger_Adapter.out.g_31_outputFileHTML22
g_31_outFileTSV33 = Space_Ranger_Adapter.out.g_31_outFileTSV33
g_31_outputDir44 = Space_Ranger_Adapter.out.g_31_outputDir44
g_31_h5_file55 = Space_Ranger_Adapter.out.g_31_h5_file55
g_31_h5_file66 = Space_Ranger_Adapter.out.g_31_h5_file66
g_31_h5_file77 = Space_Ranger_Adapter.out.g_31_h5_file77
g_31_outputDir88 = Space_Ranger_Adapter.out.g_31_outputDir88


SpatialSeuratAnalysis(g_3_space_ranger_out_targz00_g_33,g_40_1_g_33,g_42_2_g_33,g_43_3_g_33)
g_33_directory00 = SpatialSeuratAnalysis.out.g_33_directory00
g_33_rdsFile10_g_35 = SpatialSeuratAnalysis.out.g_33_rdsFile10_g_35


if (!((params.integrate_samples && (params.integrate_samples == "yes")) || !params.integrate_samples)){
g_33_rdsFile10_g_35.set{g_35_rdsFile00_g_45}
g_35_outputFileHTML11 = Channel.empty()
} else {

IntegrateSeurats(g_33_rdsFile10_g_35.collect(),g_42_1_g_35,g_43_2_g_35,g_40_3_g_35)
g_35_rdsFile00_g_45 = IntegrateSeurats.out.g_35_rdsFile00_g_45
g_35_outputFileHTML11 = IntegrateSeurats.out.g_35_outputFileHTML11
}


Create_h5ad(g_35_rdsFile00_g_45)
g_45_h5ad_file00 = Create_h5ad.out.g_45_h5ad_file00


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
