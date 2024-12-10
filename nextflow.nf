$HOSTNAME = ""
params.outdir = 'results'  


if (!params.reference_genome){params.reference_genome = ""} 
if (!params.Probe_Set){params.Probe_Set = ""} 
if (!params.Fastq_Reads){params.Fastq_Reads = ""} 
if (!params.CytAssist_Archive){params.CytAssist_Archive = ""} 
if (!params.mate){params.mate = ""} 

g_8_1_g_3 = file(params.reference_genome, type: 'any')
g_9_2_g_3 = file(params.Probe_Set, type: 'any')
if (params.Fastq_Reads){
Channel
	.fromFilePairs( params.Fastq_Reads,checkExists:true , size: params.mate == "single" ? 1 : params.mate == "pair" ? 2 : params.mate == "triple" ? 3 : params.mate == "quadruple" ? 4 : -1 ) 
	.set{g_11_3_g_3}
  } else {  
	g_11_3_g_3 = Channel.empty()
 }

g_13_0_g_3 = file(params.CytAssist_Archive, type: 'any')
Channel.value(params.mate).set{g_18_4_g_3}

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
 path reference
 path probe_set_csv
 tuple val(name), file(reads)
 val mate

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
inferred_cyt_image=""
inferred_area_id=\$(echo $sample_id | cut -d'-' -f2)
echo "inferred Area: \$inferred_area_id"

for image_tif in IMAGES/*; do
    if [[ "\$image_tif" == *"_\${inferred_area_id}_"* ]]; then
        inferred_cyt_image="\$image_tif"
        break
    fi
done

if [[ -z "\$inferred_cyt_image" ]]; then
    echo "Error: Could not infer Cytassist image from sample name: $sample_id"
    exit 1
fi

echo "=======Preparing reference======="
echo "Reference: $reference"
mkdir REF
tar -C REF/ --strip-components=1 -xzf $reference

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

process Space_Ranger_Count_copy {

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

publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${sample_id}.filtered.norm.rds$/) "filtered_suerat_norm_rds/$filename"}
publishDir params.outdir, mode: 'copy', saveAs: {filename -> if (filename =~ /${sample_id}_report.html$/) "overview_report/$filename"}
input:
 tuple val(sample_id), file(in_spaceranger_outs)

output:
 path "${sample_id}.filtered.rds"  ,emit:g_33_rdsFile00 
 path "${sample_id}.filtered.norm.rds"  ,emit:g_33_rdsFile11 
 path "${sample_id}_report.html"  ,emit:g_33_outputFileHTML22 

container "quay.io/viascientific/spatial-seurat:5.1.0"


script:
"""
mkdir ${sample_id}
tar -C ${sample_id} --strip-components=1 -xzf $in_spaceranger_outs

mv ${sample_id}/outs ${sample_id}_outs

echo "Space ranger output contents:"

export curr_dir=\$(pwd)

echo "Current Dir: \${curr_dir}"

export RMD_PATH=\$(which seurat_10x_prep.Rmd)
export IN_DIR=\$(readlink -f '${sample_id}_outs')

echo "Sample ID: $sample_id"
echo "Rmd path: \${RMD_PATH}"

Rscript -e "
  setwd( Sys.getenv('curr_dir') );
  input_dir <- Sys.getenv('IN_DIR');
  sample_id <- '$sample_id';
  output_directory <- Sys.getenv('curr_dir');
  rmarkdown::render(
    input = Sys.getenv('RMD_PATH'),
    output_file = '${sample_id}_report.html',
    output_dir = Sys.getenv('curr_dir'),
    params = list(
    	input_dir = input_dir,
    	sample_id = sample_id,
    	output_directory = output_directory
    )
  )
"

echo "Current outputs:"
ls .
"""
}


workflow {


Space_Ranger_Count(g_13_0_g_3,g_8_1_g_3,g_9_2_g_3,g_11_3_g_3,g_18_4_g_3)
g_3_space_ranger_out_targz00_g_31 = Space_Ranger_Count.out.g_3_space_ranger_out_targz00_g_31
(g_3_space_ranger_out_targz00_g_33) = [g_3_space_ranger_out_targz00_g_31]


Space_Ranger_Count_copy(g_3_space_ranger_out_targz00_g_31)
g_31_cloupe00 = Space_Ranger_Count_copy.out.g_31_cloupe00
g_31_h5_file11 = Space_Ranger_Count_copy.out.g_31_h5_file11
g_31_outputFileHTML22 = Space_Ranger_Count_copy.out.g_31_outputFileHTML22
g_31_outFileTSV33 = Space_Ranger_Count_copy.out.g_31_outFileTSV33
g_31_outputDir44 = Space_Ranger_Count_copy.out.g_31_outputDir44
g_31_h5_file55 = Space_Ranger_Count_copy.out.g_31_h5_file55
g_31_h5_file66 = Space_Ranger_Count_copy.out.g_31_h5_file66
g_31_h5_file77 = Space_Ranger_Count_copy.out.g_31_h5_file77
g_31_outputDir88 = Space_Ranger_Count_copy.out.g_31_outputDir88


SpatialSeuratAnalysis(g_3_space_ranger_out_targz00_g_33)
g_33_rdsFile00 = SpatialSeuratAnalysis.out.g_33_rdsFile00
g_33_rdsFile11 = SpatialSeuratAnalysis.out.g_33_rdsFile11
g_33_outputFileHTML22 = SpatialSeuratAnalysis.out.g_33_outputFileHTML22


}

workflow.onComplete {
println "##Pipeline execution summary##"
println "---------------------------"
println "##Completed at: $workflow.complete"
println "##Duration: ${workflow.duration}"
println "##Success: ${workflow.success ? 'OK' : 'failed' }"
println "##Exit status: ${workflow.exitStatus}"
}
