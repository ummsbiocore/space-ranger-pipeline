$HOSTNAME = ""
params.outdir = 'results'  


if (!params.reference_genome){params.reference_genome = ""} 
if (!params.probe_set){params.probe_set = ""} 
if (!params.reads){params.reads = ""} 
if (!params.image_zip_archive){params.image_zip_archive = ""} 
if (!params.mate){params.mate = ""} 
if (!params.default_assay){params.default_assay = ""} 
if (!params.Metadata){params.Metadata = ""} 
if (!params.npcs){params.npcs = ""} 
if (!params.normalization_method){params.normalization_method = ""} 

g_8_1_g_3 = file(params.reference_genome, type: 'any')
g_9_2_g_3 = file(params.probe_set, type: 'any')
if (params.reads){
Channel
	.fromFilePairs( params.reads,checkExists:true , size: params.mate == "single" ? 1 : params.mate == "pair" ? 2 : params.mate == "triple" ? 3 : params.mate == "quadruple" ? 4 : -1 ) 
	.set{g_11_3_g_3}
  } else {  
	g_11_3_g_3 = Channel.empty()
 }

g_13_0_g_3 = file(params.image_zip_archive, type: 'any')
Channel.value(params.mate).set{g_18_4_g_3}
Channel.value(params.default_assay).set{g_40_1_g_33}
(g_40_3_g_35) = [g_40_1_g_33]
g_41_5_g_3 = file(params.Metadata, type: 'any')
Channel.value(params.npcs).set{g_42_1_g_35}
(g_42_2_g_33) = [g_42_1_g_35]
Channel.value(params.normalization_method).set{g_43_2_g_35}
(g_43_3_g_33) = [g_43_2_g_35]

//* autofill
if ($HOSTNAME == "default"){
    $CPU  = 30
    $MEMORY = 120
}
//* platform
//* platform
//* autofill

process Space_Ranger_Count {

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${name}.tar.gz$/) "space_ranger_output_tarball/$filename"}
input:
 path in_cyt_assist_img_archive
 path reference_genome
 path probe_set_csv
 tuple val(name), file(reads)
 val mate
 path Metadata

output:
 tuple val(name), file("${name}.tar.gz")  ,emit:g_3_space_ranger_out_targz00_g_31 

container "quay.io/viascientific/spaceranger:3.1.2"

script:

sample_id = name
nameAll = reads.toString()
nameArray = nameAll.split(' ')
if (mate == "pair"){
    read1 = nameArray[0]
    read2 = nameArray[1]
    if (nameAll.contains('.gz')) {
        runGzip = ''
    } else {
    	read1raw = read1
        read2raw = read2
        read1 = read1raw + ".gz"
        read2 = read2raw + ".gz"
        runGzip = "gzip -f ${read1raw} ${read2raw}"
    }
    mvReads = "mv " +read1 +" READS/"+ name + "_S1_L001_R1_001.fastq.gz && mv " +read2 +" READS/"+ name + "_S1_L001_R2_001.fastq.gz"  
} else {
    read1 = nameArray[0]
    if (nameAll.contains('.gz')) {
        runGzip = ''
    } else {
    	read1raw = read1
        read1 = read1raw + ".gz"
        runGzip = "gzip -f ${read1raw}"
    }
    mvReads = "mv " +read1 +" READS/"+ name + "_S1_L001_R1_001.fastq.gz"
}

localmem = task.memory.toGiga().intValue()
localcores = task.cpus -2

"""
echo "=======Prepare Reads======="
# The following naming for FASTQ files is expected ${name}_S1_L00[Lane Number]_[Read Type]_001.fastq.gz
$runGzip
mkdir READS
$mvReads

ls -l READS

echo "=======Variables======="
echo "Reads: $reads"
echo "Sample name: $sample_id"

export usable_cores=\$(( \$(nproc) -2 ))
echo "Spaceranger count requested cores: $localcores"
echo "Spaceranger count requested memory: $localmem"

echo "=======Extract Cytassist archive======="
mkdir -p IMAGES

unzip -j $in_cyt_assist_img_archive -d IMAGES || true

echo "=======Inferring correct Cytassist image======="
export inferred_cyt_image=\$(find_slide.sh IMAGES ${Metadata} ${name})

echo "=======Preparing reference======="
echo "Reference: $reference_genome"
mkdir REF
tar -C REF/ --strip-components=1 -xzf $reference_genome

echo "=======Running Spaceranger======="
spaceranger count \
    --id="${name}" \
    --sample="$sample_id" \
	--transcriptome="REF" \
	--fastqs="READS" \
	--probe-set="$probe_set_csv" \
	--cytaimage="\$inferred_cyt_image" \
	--localcores="$localcores"\
	--localmem="$localmem" \
	--disable-ui \
	--create-bam=false
	
echo "=======Processing Spaceranger outputs======="
tar -zcf ${name}.tar.gz ${name}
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
 path "integration_result/integrated.rds"  ,emit:g_35_rdsFile00_g_37 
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
 path "*.h5ad"  ,emit:g_37_h5ad_file00 

label 'scrna_seurat'

script:
"""
#!/usr/bin/env Rscript

# libraries
library(Seurat)
library(SeuratDisk)

# read data
seurat_obj <- readRDS("${seurat_obj}")

for (var in colnames(seurat_obj@meta.data)) {
  if (is.factor(seurat_obj@meta.data[,var])) {
    seurat_obj@meta.data[,var]=as.character(seurat_obj@meta.data[,var])
  }
}

# save h5ad file
seu_name <- gsub(".rds","","${seurat_obj}")
SaveH5Seurat(seurat_obj, filename = paste0(seu_name,".h5Seurat"))
Convert(paste0(seu_name,".h5Seurat"), dest = "h5ad")
"""


}


workflow {


Space_Ranger_Count(g_13_0_g_3,g_8_1_g_3,g_9_2_g_3,g_11_3_g_3,g_18_4_g_3,g_41_5_g_3)
g_3_space_ranger_out_targz00_g_31 = Space_Ranger_Count.out.g_3_space_ranger_out_targz00_g_31
(g_3_space_ranger_out_targz00_g_33) = [g_3_space_ranger_out_targz00_g_31]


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
g_33_rdsFile10_g_35.set{g_35_rdsFile00_g_37}
g_35_outputFileHTML11 = Channel.empty()
} else {

IntegrateSeurats(g_33_rdsFile10_g_35.collect(),g_42_1_g_35,g_43_2_g_35,g_40_3_g_35)
g_35_rdsFile00_g_37 = IntegrateSeurats.out.g_35_rdsFile00_g_37
g_35_outputFileHTML11 = IntegrateSeurats.out.g_35_outputFileHTML11
}


Create_h5ad(g_35_rdsFile00_g_37)
g_37_h5ad_file00 = Create_h5ad.out.g_37_h5ad_file00


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
