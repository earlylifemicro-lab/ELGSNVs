############### Gut microbial SNv ###################################
.libPaths()
.libPaths(c("D:/2_Software/R/install/R-4.5.1/library_shuang",
            "D:/2_Software/R/install/R-4.5.1/library"))
.libPaths()

# Set working directory
setwd("D:/3_Projects/2_Children_jaundice/3_R_analysis")


### Necessary Packages 
library(data.table)
library(ggplot2)
library(readxl)
library(dplyr)
library(writexl)
library(ggpubr)
library(tidyr)

### Load phyloseq data
load("D:/3_Projects/2_Children_jaundice/3_R_analysis/Result2_R.RData")
save.image(file = "D:/3_Projects/2_Children_jaundice/3_R_analysis/Result2_R.RData")


############ Result 2: The developmental trajectory of microbial SNVs in the gut from birth to 3 years old #####
#### Metadata information ####

meta_df <- read_excel("D:/3_Projects/2_Children_jaundice/3_R_analysis/41467_2022_32805_MOESM3_ESM.xlsx")
# SubjectID: child identifier
# DOL: days of life
dim(meta_df)# 6122
length(unique(meta_df$Run))# 3+7
length(unique(meta_df$SampleID))

colnames(meta_df)
str(meta_df)
summary(meta_df$DOL);mean(meta_df$DOL, na.rm = TRUE);sd(meta_df$DOL, na.rm = TRUE)
table(meta_df$Time_new)
meta_df$sample2 <- meta_df$Run
table(meta_df$Country);table(is.na(meta_df$Country))
unique(meta_df$Country)
# Italy, Sweden, US, Bangladesh, New_Zealand, Singapore, Finland, UK, Russia, Estonia, Luxembourg
# Russia spans Europe and Asia, but was assigned to Europe here because most samples are from the European region.
meta_df$Continent <- ifelse(meta_df$Country %in%c("Italy", "Sweden", "Finland", "UK","Estonia","Luxembourg","Russia"),"Europe",
                            ifelse(meta_df$Country %in%c("Bangladesh", "Singapore"),"Asia",
                                   ifelse(meta_df$Country %in%c("New_Zealand"),"Oceania",
                                          ifelse(meta_df$Country %in%c("US"),"North America",NA ))))
table(is.na(meta_df$Continent))
table(meta_df$Continent,meta_df$DOL)
colnames(meta_df)
meta_df$Study <- ifelse(meta_df$Study=="NA",NA,meta_df$Study)
meta_df$Run <- ifelse(meta_df$Run=="NA",NA,meta_df$Run)
meta_df$SampleID <- ifelse(meta_df$SampleID=="NA",NA,meta_df$SampleID)
meta_df$SubjectID <- ifelse(meta_df$SubjectID=="NA",NA,meta_df$SubjectID)
meta_df$DOL <- ifelse(meta_df$DOL=="NA",NA,meta_df$DOL)
meta_df$Delivery <- ifelse(meta_df$Delivery=="NA",NA,meta_df$Delivery)
meta_df$Country <- ifelse(meta_df$Country=="NA",NA,meta_df$Country)
meta_df$Gender <- ifelse(meta_df$Gender=="NA",NA,meta_df$Gender)
meta_df$Term <- ifelse(meta_df$Term=="NA",NA,meta_df$Term)
meta_df$Feed <- ifelse(meta_df$Feed=="NA",NA,meta_df$Feed)



##### Time column
meta_df$DOL <- as.numeric(meta_df$DOL)
meta_df <- meta_df %>%
  mutate(Time_new=case_when(DOL>=0 & DOL<=1 ~ "0",
                            DOL>1 & DOL<=14 ~ "0.5",
                            DOL>14 & DOL<=30 ~ "1",
                            DOL>30 & DOL<=90 ~ "3",
                            DOL>90 & DOL<=180 ~ "6",
                            DOL>180 & DOL<=360 ~ "12",
                            DOL>360 & DOL<=540 ~ "18",
                            DOL>540 & DOL<=720 ~ "24",
                            DOL>720 & DOL<=900 ~ "30",
                            DOL>900  ~ "36"),
         Time_new2=case_when(DOL>=0 & DOL<=1 ~ "0",
                             DOL>1 & DOL<=14 ~ "0.5",
                             DOL>14 & DOL<=30 ~ "1",
                             DOL>30 & DOL<=180 ~ "6",
                             DOL>180 & DOL<=540 ~ "12",
                             DOL>540 & DOL<=900 ~ "24",
                             DOL>900  ~ "36")
  )
meta_df$Time_new <- as.numeric(meta_df$Time_new)
meta_df$Time_new2 <- as.numeric(meta_df$Time_new2)
table(meta_df$Time_new,meta_df$Time_new2)
table(meta_df$Time_new)
#  0  0.5    1   12   18   24    3   30   36    6   months
# 326 1512 1128  942  390  309  896   76   44  424 
table(meta_df$Time_new2)
#  0  0.5    1    6   12   24   36 months
# 326 1512 1128 1320 1332  385   44 
meta_final <- meta_df
str(meta_final)
write_xlsx(meta_final, "meta_final.xlsx")




### Fig. 2a Microbial SNV rate across all time points ############
all_samples.genome_info.tsv #

library(tidyverse)

all_samples.genome_info <- read_tsv(
  "all_samples.genome_info.tsv",
  show_col_types = FALSE
)
View(all_samples.genome_info)

# Sample-level SNV rate 
# Count the total number of SNV sites in each sample across all genomes.
# Sum SNV counts across genomes for each sample.
colnames(all_samples.genome_info)
table(all_samples.genome_info$length==0)
table(all_samples.genome_info$breadth_minCov==0)# Contains zero values
table(all_samples.genome_info$SNV_count==0)# Contains zero values
snv_sample2 <- all_samples.genome_info %>%
  mutate(SNV_rate = SNV_count/(length*breadth_minCov+ 1e-10))

View(snv_sample2)

snv_sample3 <- snv_sample2 %>%
  group_by(sample2) %>%
  summarise(
    SNV_rate_mean = mean(SNV_rate),
    .groups = "drop"
  )
snv_sample3
table(snv_sample3$SNV_rate_mean==0)# T-10

# Merge data
meta_final <- meta_final %>%
  left_join(snv_sample3 %>% dplyr::select(sample2, SNV_rate_mean), by = "sample2")
str(meta_final)

## Plot: Time_new ~ SNV_rate_mean
str(meta_final)
table(meta_final$Time_new2)

meta_final$Time_new2 <- factor(meta_final$Time_new2)
table(meta_final$Time_new2)
library(ggpubr)

my_com <- list(c("0","0.5"), c("0.5","1"), c("1","6"), c("6","12"), c("12","24"), c("24","36"))

my_col <- c("0"="#8c510a", "0.5"="#bf812d", "1"="#dfc27d", "6"="#c7eae5", "12"="#80cdc1", 
            "24"="#35978f", "36"="#01665e")

test <- meta_final %>% subset(!is.na(Time_new2)) %>% as.data.frame()
stat.test <- compare_means(
  SNV_rate_mean ~ Time_new2,
  data = test,
  method = "wilcox.test",
  p.adjust.method = "fdr",
  comparisons = my_com
)

# Keep only the predefined pairwise comparisons in my_com.
stat.test <- stat.test %>%
  filter(interaction(group1, group2, sep = "") %in%
           interaction(map_chr(my_com, 1), map_chr(my_com, 2), sep = ""))

# Add y.position values for each comparison on the log10 scale.
#stat.test$y.position <- seq(0.005, 0.009, length.out = nrow(stat.test))
stat.test$y.position <- seq(0.00000001, 0.1, length.out = nrow(stat.test))

# Plot
p_snv_rate_overtime <- ggplot(test, aes(x = Time_new2, y = SNV_rate_mean)) +
  geom_jitter(aes(color = Time_new2), alpha = 0.5) +
  geom_boxplot(alpha = 0.1, outlier.shape = NA) +
  scale_y_log10() +
  stat_pvalue_manual(stat.test, label = "p.adj", tip.length = 0.01, size = 2.5) +
  # ylim(0,0.1)+
  theme_bw() +
  scale_color_manual(values=my_col)+
  scale_fill_manual(values=my_col)+
  xlab("Chronologic age (months)")+
  ylab("Microbial SNV rate (log10)")+
  theme(panel.grid = element_blank(), text = element_text(size = 11))
p_snv_rate_overtime
# Save as 4.5 * 3.7





### Fig. 2b Microbial nucleotide diversity across all time points ############
# Sample-level nucleotide diversity
# Count the total number of SNV sites in each sample across all genomes.
# Sum SNV counts across genomes for each sample.
colnames(all_samples.genome_info)
table(all_samples.genome_info$length==0)
table(all_samples.genome_info$breadth_minCov==0)# Contains zero values
table(all_samples.genome_info$SNV_count==0)# Contains zero values
table(all_samples.genome_info$nucl_diversity==0)# Contains zero values
View(all_samples.genome_info)
range(all_samples.genome_info$coverage)
table(all_samples.genome_info$coverage==0)
table(all_samples.genome_info$coverage>1)

snv_sample4 <- all_samples.genome_info %>%
  subset(!is.na(nucl_diversity)) %>%
  mutate(eff_len = length * breadth_minCov * log10(coverage+1)) %>%
  group_by(sample2) %>%
  summarise(
    pi_sample = weighted.mean(nucl_diversity, w = eff_len, na.rm = TRUE),
    .groups = "drop"
  )

snv_sample4
table(snv_sample4$pi_sample==0)# T-2

# Merge data
meta_final <- meta_final %>%
  left_join(snv_sample4 %>% dplyr::select(sample2, pi_sample), by = "sample2")
str(meta_final)
write_xlsx(meta_final, "meta_final.xlsx")


## Plot: Time_new ~ nucl_diversity_mean
str(meta_final)
table(meta_final$Time_new2)

meta_final$Time_new2 <- factor(meta_final$Time_new2,levels = c(0,0.5,1,6,12,24,36))
table(meta_final$Time_new2)
library(ggpubr)

my_com <- list(c("0","0.5"), c("0.5","1"), c("1","6"), c("6","12"), c("12","24"), c("24","36"))
my_col <- c("0"="#8c510a", "0.5"="#bf812d", "1"="#dfc27d", "6"="#c7eae5", "12"="#80cdc1", 
            "24"="#35978f", "36"="#01665e")

test <- meta_final %>% subset(!is.na(Time_new2)) %>% as.data.frame()
stat.test <- compare_means(
  pi_sample ~ Time_new2,
  data = test,
  method = "wilcox.test",
  p.adjust.method = "fdr",
  comparisons = my_com
)

# Keep only the predefined pairwise comparisons in my_com.
stat.test <- stat.test %>%
  filter(interaction(group1, group2, sep = "") %in%
           interaction(map_chr(my_com, 1), map_chr(my_com, 2), sep = ""))

# Add y.position values for each comparison on the log10 scale.
#stat.test$y.position <- seq(0.2, 1, length.out = nrow(stat.test))
stat.test$y.position <- seq(0.00000001, 0.1, length.out = nrow(stat.test))

# Plot
p_pi_nucl_diversity_overtime <- ggplot(test, aes(x = Time_new2, y = pi_sample)) +
  geom_jitter(aes(color = Time_new2), alpha = 0.5) +
  geom_boxplot(alpha = 0.1, outlier.shape = NA) +
  scale_y_log10() +
  stat_pvalue_manual(stat.test, label = "p.adj", tip.length = 0.01, size = 2.5) +
  theme_bw() +
  scale_color_manual(values=my_col)+
  scale_fill_manual(values=my_col)+
  xlab("Chronologic age (months)")+
  ylab("Weighted nucleotide diversity (log10)")+
  theme(panel.grid = element_blank(), text = element_text(size = 11))
p_pi_nucl_diversity_overtime
# Save as 4.5 * 3.7


p_snv_rate_overtime
p_nucl_diversity_overtime





##### Supplementary Fig. S3: Validation of inStrain re-filtering and robustness of age-associated microbial genomic variation under stringent thresholds #####

##### Supplementary Fig. S3a-d: Supplementary Fig. S3a-d: Refilter validation ####

###### Compare inStrain direct profiling at 10×/10% with refiltering at 10×/10% ####

###### On the Linux server:

######## Validate inStrain refiltering, refilter all samples and merge profile output files 


# Check the raw_snp_table.csv.gz file
cd /mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain/bam_rerun1/SRR7411297_1_kneaddata_paired_sorted/raw_data

# zcat raw_snp_table.csv.gz | head -n 10
zless raw_snp_table.csv.gz

## Confirm the version of the original profile
# The original profile already contains raw_data/attributes.tsv
grep -i version /mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain/bam_rerun1/SRR7411307_1_kneaddata_paired_sorted/raw_data/attributes.tsv
# For profiles generated with version 1.10.0, the updated script attempts to use the statistical null model of the original version to keep the stringent refiltering results comparable to the original SNV calls.

## As Matt explained, if profiles were generated with an inStrain version before 1.12, the script uses the SNV thresholds of that version by default, keeping the sensitivity analysis comparable to the main results.
## However, the updated refiltering script (v1.12, updated on 2026.10.08) is not fully compatible with the previously installed version (v1.10).
# The inStrain version in the instrain_clean environment is not fully compatible with the updated refilter_profile.py.

# Check both instrain_clean and instrain_env environments
for env in instrain_clean instrain_env; do
echo "===== $env ====="

conda run -n "$env" python -c "
import inStrain
import inStrain.profile.snv_utilities as su
from importlib.metadata import version

print('Version:', version('inStrain'))
print('Path:', inStrain.__file__)
print('Has load_null_model:', hasattr(su, 'load_null_model'))
"
done
# Has load_null_model: False
# The installed snv_utilities.py does not contain the load_null_model() function.

## Create a new environment with the latest inStrain version
# Clone the conda environment
conda create -n instrain_refilter --clone instrain_clean -y

# Activate the newly created environment
conda activate instrain_refilter

# Check the Python path
which python
# Expected: /mnt/data/ShuangPeng/Software/Miniconda3/envs/instrain_refilter/bin/python

## Download the updated inStrain GitHub source code
mkdir -p /mnt/data/ShuangPeng/Software/inStrain_v1.12_github

cd /mnt/data/ShuangPeng/Software/inStrain_v1.12_github

# git clone https://github.com/MrOlm/inStrain.git
# Error: fatal: unable to access 'https://github.com/MrOlm/inStrain.git/': GnuTLS recv error (-110): The TLS connection was non-properly terminated.

git -c http.version=HTTP/1.1 clone \
--depth 1 \
https://github.com/MrOlm/inStrain.git

# http.version=HTTP/1.1: Attempt to avoid connectivity issues with HTTP/2 and GitHub in some network environments.
# --depth 1: Download only the latest commit to reduce data transfer.

# Enter the repository
cd inStrain

# Check whether the new file exists
ls -lh auxiliary_scripts/refilter_profile.py

# Record the version
git rev-parse HEAD
# Record the Git commit ID to identify the exact code version used in the Methods.
# e8de8673cc0a08a3ad85682611afc21236e8393f

## Install the updated inStrain
conda activate instrain_refilter
# Check again
which python

# Run the following command in the downloaded inStrain GitHub repository:
python -m pip install --no-deps .

# --no-deps installs the updated inStrain code while retaining existing dependencies in the cloned environment. This reduces the risk of unintended version changes but does not guarantee dependency compatibility.
# Install the GitHub master source code rather than the older PyPI version.

## Check compatibility after installation
python - <<'PY'
import inStrain
import inStrain.profile.snv_utilities as su
from importlib.metadata import version

print("Version:", version("inStrain"))
print("Path:", inStrain.__file__)
print("Has load_null_model:", hasattr(su, "load_null_model"))
print("Has call_snv_site:", hasattr(su, "call_snv_site"))
PY

# Expected:
# Has load_null_model: True
# Has call_snv_site: True

# Test whether the updated auxiliary script can run:
python auxiliary_scripts/refilter_profile.py --help
# If --min_cov, --min_freq and --original_min_cov are displayed, the basic program imports and command-line parsing are working.


### Test stringent SNV filtering in the selected samples
## Randomly select 22 samples for validation
# Directory containing the original BAM files
SRC=/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/bam

# Destination directory
DST=/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/check_20samples/bam

mkdir -p "$DST"

# IDs of the 22 samples
samples=(
  ERR1600434
  ERR3404629
  ERR3404729
  ERR3404776
  ERR3404804
  ERR3404849
  ERR3404947
  ERR3405357
  ERR3405390
  ERR3405456
  SRR10527829
  SRR3131704
  SRR3132085
  SRR3132231
  SRR3132449
  SRR4305055
  SRR5273886
  SRR5405628
  SRR5405695
  SRR5405956
  SRR6257450
  SRR9061457
)

# Construct the 66 expected filenames
declare -A wanted seen

for sample in "${samples[@]}"; do
for suffix in flagstat.txt sorted.bam sorted.bam.bai; do
wanted["${sample}_1_kneaddata_paired_sorted.${suffix}"]=1
done
done

# Recursively locate and copy the files
while IFS= read -r -d '' file; do
filename="${file##*/}"

if [[ -n "${wanted[$filename]:-}" ]]; then
if [[ -n "${seen[$filename]:-}" ]]; then
echo "WARNING: duplicate filename: $file"
else
  echo "Copying: $filename"
rsync -a --info=progress2 "$file" "$DST/"
seen["$filename"]=1
fi
fi
done < <(find "$SRC" -type f -print0)

# Check for missing files
echo "Found ${#seen[@]} / 66 files"

for filename in "${!wanted[@]}"; do
if [[ -z "${seen[$filename]:-}" ]]; then
echo "MISSING: $filename"
fi
done



### inStrain profiling
# Step 1. Set paths
WORK="/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/check_20samples"

BAM_DIR="${WORK}/bam"
OUT_BASE="${WORK}/instrain/profile_10x_10pct"
LOG_DIR="${WORK}/logs_10x_10pct"

REF_FASTA="/mnt/data/ShuangPeng/Database/ELGG_representatives_2172/index/reps.concat.fa"
STB="/mnt/data/ShuangPeng/Database/ELGG_representatives_2172/index/reps.concat.stb"
GENES_FASTA="/mnt/data/ShuangPeng/Database/ELGG_representatives_2172/gene/reps.concat.genes.fixed.fna"

cd "$WORK"

pwd

# Step 2. Set parameters
THREADS_IS=4
JOBS=22

# 10x/10% sensitivity analysis
IS_THRESHOLDS="--min_cov 10 --min_freq 0.10"

# To reproduce the original default 5x/5% thresholds,
# change the previous line to IS_THRESHOLDS=""
# and rename OUT_BASE and LOG_DIR to 5x_5pct.

# Limit additional threads
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export MALLOC_ARENA_MAX=2
export TMPDIR="${TMPDIR:-/tmp}"

# Step 3. Check the software and database
conda activate instrain_env

python -c "from importlib.metadata import version; print(version('inStrain'))"

command -v inStrain
command -v samtools
command -v parallel

conda activate instrain_clean
command -v inStrain
command -v samtools
command -v parallel
inStrain profile -h | grep -E "min_cov|min_freq|database_mode|skip_plot_generation"
# Confirm that the threshold parameters are available in the current environment

conda activate instrain_env

# Check the database
ls -lh "$REF_FASTA" "$STB" "$GENES_FASTA"


# Step 4. Generate the list of 22 samples
# Check the 22 BAM files
find "$BAM_DIR" -maxdepth 1 -name "*.sorted.bam" -type f | wc -l

# Check the BAI files:
find "$BAM_DIR" -maxdepth 1 -name "*.sorted.bam.bai" -type f | wc -l

# Check basic BAM integrity:
samtools quickcheck -v "$BAM_DIR"/*.sorted.bam
echo $?
  
  # An exit code of 0 indicates that all supplied BAM files passed the basic structural check.
  
  # Generate the list of all 22 sample names:
  LIST="${WORK}/samples22.txt"

find "$BAM_DIR" -maxdepth 1 -type f \
-name "*.sorted.bam" -printf '%f\n' \
| sed 's/\.sorted\.bam$//' \
| sort > "$LIST"

# View
wc -l "$LIST"
cat "$LIST"


# Step 5. Create output directories
mkdir -p "$OUT_BASE"
mkdir -p "$LOG_DIR"
LIST22="$PWD/samples22.txt"

# Step 6. Run inStrain profile
# Export path variables for GNU Parallel:
export BAM_DIR OUT_BASE LOG_DIR
export REF_FASTA STB GENES_FASTA
export THREADS_IS IS_THRESHOLDS

conda activate instrain_clean
echo "===== Starting 22 inStrain profiles ====="

parallel -j "$JOBS" --memfree 24G \
--bar \
--halt soon,fail=1 \
--joblog "${WORK}/profile21_joblog.tsv" \
'inStrain profile "$BAM_DIR/{}.sorted.bam" "$REF_FASTA" \
    -o "$OUT_BASE/{}" \
    -p "$THREADS_IS" \
    -g "$GENES_FASTA" \
    -s "$STB" \
    --database_mode \
    --skip_plot_generation \
    $IS_THRESHOLDS \
    > "$LOG_DIR/{}.profile.log" 2>&1' \
:::: "$LIST22"

# -j "$JOBS": Run 22 samples concurrently.
# {}: Substitute the sample name.
# :::: "$LIST22": Read the list of 22 samples.
# --bar: Display a progress bar.
# --joblog: Record the exit status of each job.


## Step 7. Monitor progress in another Linux terminal
cd /mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/check_20samples

# Check whether log files were generated
ls -lh logs_10x_10pct/
  
  # View the log for this sample
  tail -n 30 logs_10x_10pct/SRR9061457_1_kneaddata_paired_sorted.profile.log
# Check for the following messages
# inStrain profile Step 1. Filter reads
# inStrain profile Step 2. Profile scaffolds
# inStrain profile Step 4. Make genome-wide
# inStrain profile finished

# Check whether inStrain is still running
ps -u "$USER" -o pid,etime,%cpu,%mem,stat,cmd | grep '[i]nStrain'

# Check the current processing stage for a sample:
tail -n 30 \
instrain/profile_10x_10pct/SRR9061457_1_kneaddata_paired_sorted/log/log.log


## Check how many of the 22 samples have finished using the GNU Parallel job log
cd /mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/check_20samples

awk -F '\t' '
NR > 1 {
    total++
    if ($7 == 0) success++
    else failed++
}
END {
    print "Finished:", total
    print "Successful:", success
    print "Failed:", failed
    print "Remaining:", 22-total
}' profile21_joblog.tsv


# Step 8. Summarize results
# Check all 22 samples
find "$OUT_BASE" -type f \
\( -name "*_genome_info.tsv" -o -name "*_genome_info.tsv.gz" \) \
| wc -l

# Check SNV files
find "$OUT_BASE" -type f \
\( -name "*_SNVs.tsv" -o -name "*_SNVs.tsv.gz" \) \
| wc -l

# Check failed jobs
awk 'NR > 1 && $7 != 0 {print}' \
"$WORK/profile21_joblog.tsv" 

# Check how many of the 22 jobs exited successfully
WORK=/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/check_20samples

awk -F '\t' '
NR > 1 {
    total++
    if ($7 == 0) success++
    else failed++
}
END {
    print "Finished:", total+0
    print "Successful:", success+0
    print "Failed:", failed+0
}' "$WORK/profile21_joblog.tsv"

# Confirm that result files are not empty
OUT_BASE="$WORK/instrain/profile_10x_10pct"

find "$OUT_BASE" -type f \
\( -name "*_SNVs.tsv" -o -name "*_genome_info.tsv" \) \
-empty



######### Refilter the selected validation samples
conda activate instrain_refilter

### Step 1. Set paths
THREADS=4
JOBS=21

ROOT="/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results"
SRC_ROOT="${ROOT}/instrain"
WORK="${ROOT}/check_20samples"
BAM_DIR="${WORK}/bam"
OLD_OUT="${WORK}/instrain/profile_5x_5pct"
NEW_OUT="${WORK}/instrain/refilter_10x_10pct"
DIRECT_OUT="${WORK}/instrain/profile_10x_10pct"
LOG_DIR="${WORK}/logs_refilter"
GENES_FASTA="/mnt/data/ShuangPeng/Database/ELGG_representatives_2172/gene/reps.concat.genes.fixed.fna"

mkdir -p "$OLD_OUT" "$NEW_OUT" "$LOG_DIR"
cd "$WORK"

# Check
pwd
ls -ld "$SRC_ROOT" "$OLD_OUT" "$NEW_OUT" "$DIRECT_OUT"

### Step 2. Generate the list of 22 sample names
SAMPLES="${WORK}/samples22.txt"

find "$BAM_DIR" -maxdepth 1 -type f \
-name "*.sorted.bam" -printf '%f\n' \
| sed 's/\.sorted\.bam$//' \
| sort -u > "$SAMPLES"

# Check
wc -l "$SAMPLES"
cat "$SAMPLES"

### Step 3. Locate the original profiles for the samples
INDEX="${WORK}/all_profile_locations.tsv"

find "$SRC_ROOT" -mindepth 2 -maxdepth 2 \
-type d -name "*_kneaddata_paired_sorted" \
-printf '%f\t%p\n' \
> "$INDEX"

# Retain only the 22 selected samples
MAP="${WORK}/profile22_source_paths.tsv"

awk -F '\t' \
'NR==FNR {wanted[$1]=1; next}
   ($1 in wanted) {print $1 "\t" $2}' \
"$SAMPLES" "$INDEX" \
| sort > "$MAP"

# Check
wc -l "$MAP"
cat "$MAP"

# Check for duplicate samples
cut -f1 "$MAP" | sort | uniq -d

# Check which samples were not found
comm -23 "$SAMPLES" <(cut -f1 "$MAP" | sort -u)

# Check whether the original raw_data files are complete
parallel --colsep '\t' \
'test -s "{2}/raw_data/raw_snp_table.csv.gz" &&
   test -s "{2}/raw_data/covT.hd5" &&
   test -s "{2}/raw_data/clonT.hd5" &&
   test -s "{2}/raw_data/attributes.tsv"' \
:::: "$MAP"

echo "Check exit code: $?"
# An exit status of 0 means that all tested source directories passed these non-empty-file checks.

### Step 4. Copy the available original profiles
# Use cp -a to copy the entire profile directory, including raw_data/, output/, log/ and figures/. The original data are not deleted.
export OLD_OUT

parallel -j 2 \
--colsep '\t' \
--bar \
--halt soon,fail=1 \
--joblog "$WORK/copy22_joblog.tsv" \
'test ! -e "$OLD_OUT/{1}" &&
   cp -a -- "{2}" "$OLD_OUT/{1}"' \
:::: "$MAP"

echo "Copy exit code: $?"

# Check after copying
find "$OLD_OUT" -mindepth 1 -maxdepth 1 -type d | wc -l

# Check for failed copy jobs
awk 'NR > 1 && $7 != 0 {print}' "$WORK/copy22_joblog.tsv"

# Check
SAMPLE=$(head -n 1 "$SAMPLES")

ls -lh "$OLD_OUT/$SAMPLE/raw_data/"
ls -lh "$OLD_OUT/$SAMPLE/output/"
# Original profiles → check_20samples/instrain/profile_5x_5pct/

# Check the version in the instrain_refilter environment:
python -c "from importlib.metadata import version; print(version('inStrain'))"

# Set the script path:
WORK="/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/check_20samples"
SCRIPT="${WORK}/refilter_profile.py"

## Step 5. Obtain the refiltering script
# https://github.com/MrOlm/inStrain/blob/master/auxiliary_scripts/refilter_profile.py?utm_source 
# Download the script manually
# Upload it to /mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/check_20samples
# /mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/check_20samples/refilter_profile.py

# Check the file
ls -lh "$SCRIPT"

# Check the script
python -m py_compile "$SCRIPT"
echo "Compile exit code: $?"
# An exit code of 0 indicates that the Python syntax check passed.

# Verify the script
python "$SCRIPT" --help
echo "Help exit code: $?"
# The help output should display --min_cov, --min_freq, -g and -p. These are valid parameters in the script.

# Record the script checksum for reproducibility:
sha256sum "$SCRIPT" > "$WORK/refilter_profile.sha256"

### Step 6. Generate the list of 21 samples
LIST="${WORK}/samples21_refilter.txt"

find "$OLD_OUT" -mindepth 1 -maxdepth 1 -type d \
-printf '%f\n' | sort > "$LIST"

# Check
wc -l "$LIST"
cat "$LIST"

# Export parameters
export SCRIPT OLD_OUT NEW_OUT LOG_DIR GENES_FASTA THREADS
# Set the job log
JOBLOG="${WORK}/refilter21_joblog.tsv"

# Run the refiltering jobs:
parallel -j "$JOBS" \
--bar \
--halt soon,fail=1 \
--joblog "$JOBLOG" \
'test ! -e "$NEW_OUT/{}" &&
   python "$SCRIPT" \
     -i "$OLD_OUT/{}" \
     -o "$NEW_OUT/{}" \
     --min_cov 10 \
     --min_freq 0.10 \
     --original_min_cov 5 \
     --original_min_freq 0.05 \
     -g "$GENES_FASTA" \
     -p "$THREADS" \
     > "$LOG_DIR/{}.refilter.log" 2>&1' \
:::: "$LIST"

echo "Batch exit code: $?"


## Step 7. Monitor progress in another Linux terminal
# Check processes:
pgrep -af 'refilter_profile.py' | head -n 25


# Check failed GNU Parallel jobs:
awk 'NR > 1 && $7 != 0 {print}' "$JOBLOG"
# No output indicates that no failed jobs were recorded.

# Count successful jobs
awk -F '\t' 'NR > 1 {
    total++
    if ($7 == 0) success++
    else failed++
}
END {
    print "Finished:", total+0
    print "Successful:", success+0
    print "Failed:", failed+0
}' "$JOBLOG"

# Count result files
echo "Genome info:"
find "$NEW_OUT" -type f -name "*_genome_info.tsv" | wc -l

echo "SNVs:"
find "$NEW_OUT" -type f -name "*_SNVs.tsv" | wc -l

echo "Gene info:"
find "$NEW_OUT" -type f -name "*_gene_info.tsv" | wc -l

# Check the log for one sample:
SAMPLE=$(head -n 1 "$LIST")

tail -n 40 "$LOG_DIR/${SAMPLE}.refilter.log"

# The completion information is mainly recorded in log/log.log within the new profile, so check this file as well:
tail -n 30 "$NEW_OUT/$SAMPLE/log/log.log"



###### Compare inStrain direct profiling at 10×/10% with refiltering at 10×/10% 

### Step 1. Set comparison paths
WORK="/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/check_20samples"
DIRECT="${WORK}/instrain/profile_10x_10pct"
REFILTER="${WORK}/instrain/refilter_10x_10pct"
LIST="${WORK}/samples21_refilter.txt"
REPORT="${WORK}/instrain/comparison_10x_10pct"

mkdir -p "$REPORT"
export LC_ALL=C

# Check the files and headers for one sample
SAMPLE=$(head -n 1 "$LIST")

echo "$SAMPLE"

ls -lh "$DIRECT/$SAMPLE/output/"
ls -lh "$REFILTER/$SAMPLE/output/"

# Check the SNVs.tsv headers:
#head -n 1 "$DIRECT/$SAMPLE/output/${SAMPLE}_SNVs.tsv"
#head -n 1 "$REFILTER/$SAMPLE/output/${SAMPLE}_SNVs.tsv"

head -n 1 "$DIRECT/$SAMPLE/output/${SAMPLE}_SNVs.tsv" \
| tr '\t' '\n' | nl -ba

head -n 1 "$REFILTER/$SAMPLE/output/${SAMPLE}_SNVs.tsv" \
| tr '\t' '\n' | nl -ba

# 
SAMPLE=$(head -n 1 "$LIST")

A="$DIRECT/$SAMPLE/output/${SAMPLE}_SNVs.tsv"
B="$REFILTER/$SAMPLE/output/${SAMPLE}_SNVs.tsv"

#
tail -n +2 "$A" | cut -f1,2 | sort -u > "$REPORT/direct_positions.tsv"
tail -n +2 "$B" | cut -f1,2 | sort -u > "$REPORT/refilter_positions.tsv"

#
echo "Direct SNV positions:"
wc -l "$REPORT/direct_positions.tsv"

echo "Refilter SNV positions:"
wc -l "$REPORT/refilter_positions.tsv"

#
echo "Shared positions:"
comm -12 "$REPORT/direct_positions.tsv" "$REPORT/refilter_positions.tsv" | wc -l

echo "Only in direct:"
comm -23 "$REPORT/direct_positions.tsv" "$REPORT/refilter_positions.tsv" | wc -l

echo "Only in refilter:"
comm -13 "$REPORT/direct_positions.tsv" "$REPORT/refilter_positions.tsv" | wc -l
# If the last two counts are zero, all SNV positions in this sample match.

### Step 2. Compare SNVs.tsv files for the 21 samples
printf "sample\tdirect_sites\trefilter_sites\tshared_sites\tposition_only_direct\tposition_only_refilter\tcore_only_direct\tcore_only_refilter\n" \
> "$REPORT/SNV_validation.tsv"

# Run the comparison
while IFS= read -r SAMPLE; do

A="$DIRECT/$SAMPLE/output/${SAMPLE}_SNVs.tsv"
B="$REFILTER/$SAMPLE/output/${SAMPLE}_SNVs.tsv"

if [ ! -s "$A" ] || [ ! -s "$B" ]; then
echo "Missing SNV file: $SAMPLE"
continue
fi

# SNV positions
tail -n +2 "$A" | cut -f1,2 | sort -u \
> "$REPORT/${SAMPLE}.direct.positions"

tail -n +2 "$B" | cut -f1,2 | sort -u \
> "$REPORT/${SAMPLE}.refilter.positions"

PA="$REPORT/${SAMPLE}.direct.positions"
PB="$REPORT/${SAMPLE}.refilter.positions"

NA=$(wc -l < "$PA")
NB=$(wc -l < "$PB")
SHARED=$(comm -12 "$PA" "$PB" | wc -l)
ONLY_A=$(comm -23 "$PA" "$PB" | wc -l)
ONLY_B=$(comm -13 "$PA" "$PB" | wc -l)

# Core SNV fields
awk -F '\t' -v OFS='\t' \
'NR>1 {print $1,$2,$4,$11,$12,$13,$14,$19}' "$A" \
| sort > "$REPORT/${SAMPLE}.direct.core"

awk -F '\t' -v OFS='\t' \
'NR>1 {print $1,$2,$4,$11,$12,$13,$14,$19}' "$B" \
| sort > "$REPORT/${SAMPLE}.refilter.core"

CA="$REPORT/${SAMPLE}.direct.core"
CB="$REPORT/${SAMPLE}.refilter.core"

CORE_A=$(comm -23 "$CA" "$CB" | wc -l)
CORE_B=$(comm -13 "$CA" "$CB" | wc -l)

printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" \
"$SAMPLE" "$NA" "$NB" "$SHARED" \
"$ONLY_A" "$ONLY_B" "$CORE_A" "$CORE_B" \
>> "$REPORT/SNV_validation.tsv"

done < "$LIST"

# Check
column -t -s $'\t' "$REPORT/SNV_validation.tsv"
# If all results match, the last four columns should be zero for every sample.



### Step 3. Check genome_info.tsv headers:
head -n 1 "$DIRECT/$SAMPLE/output/${SAMPLE}_genome_info.tsv"
head -n 1 "$REFILTER/$SAMPLE/output/${SAMPLE}_genome_info.tsv"

## Compare key metrics in genome_info.tsv
printf "sample\tgenomes_direct\tgenomes_refilter\tonly_direct\tonly_refilter\tSNV_diff\tSNS_diff\tbreadth_minCov_diff\tnucl_diversity_diff\tcoverage_diff\n" \
> "$REPORT/genome_validation.tsv"
# Run the comparison
while IFS= read -r SAMPLE; do

A="$DIRECT/$SAMPLE/output/${SAMPLE}_genome_info.tsv"
B="$REFILTER/$SAMPLE/output/${SAMPLE}_genome_info.tsv"

awk -F '\t' -v OFS='\t' -v sample="$SAMPLE" '

    function different(a,b,tol,delta) {
        if (a == b) return 0
        if (a !~ /^[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/ ||
            b !~ /^[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/)
            return 1
        delta = (a+0)-(b+0)
        return (delta > tol || delta < -tol)
    }

    FNR==1 {
        delete c
        for(i=1;i<=NF;i++) c[$i]=i
        next
    }

    FILENAME==ARGV[1] {
        k=$(c["genome"])
        direct[k]=1
        snv[k]=$(c["SNV_count"])
        sns[k]=$(c["SNS_count"])
        breadth[k]=$(c["breadth_minCov"])
        diversity[k]=$(c["nucl_diversity"])
        coverage[k]=$(c["coverage"])
        nd++
        next
    }

    FILENAME==ARGV[2] {
        k=$(c["genome"])
        refilter[k]=1
        nr++

        if (!(k in direct)) {
            only_r++
            next
        }

        if (different(snv[k],$(c["SNV_count"]),0)) d_snv++
        if (different(sns[k],$(c["SNS_count"]),0)) d_sns++
        if (different(breadth[k],$(c["breadth_minCov"]),1e-9)) d_breadth++
        if (different(diversity[k],$(c["nucl_diversity"]),1e-10)) d_diversity++
        if (different(coverage[k],$(c["coverage"]),1e-9)) d_coverage++
    }

    END {
        for(k in direct)
            if (!(k in refilter)) only_d++

        print sample,nd+0,nr+0,only_d+0,only_r+0,\
              d_snv+0,d_sns+0,d_breadth+0,\
              d_diversity+0,d_coverage+0
    }

    ' "$A" "$B" >> "$REPORT/genome_validation.tsv"

done < "$LIST"

# View
column -t -s $'\t' "$REPORT/genome_validation.tsv"

### Step 4. Summarize the number of samples passing validation
# Check SNVs:
awk -F '\t' '
NR>1 {
    n++
    if ($5==0 && $6==0 && $7==0 && $8==0) pass++
}
END {
    print "SNV comparison"
    print "Total:",n
    print "PASS:",pass+0
    print "DIFFERENT:",n-pass
}' "$REPORT/SNV_validation.tsv"

# Check genome-level metrics:
awk -F '\t' '
NR>1 {
    n++
    if ($2==$3 && $4==0 && $5==0 && $6==0 &&
        $7==0 && $8==0 && $9==0 && $10==0) pass++
}
END {
    print "Genome comparison"
    print "Total:",n
    print "PASS:",pass+0
    print "DIFFERENT:",n-pass
}' "$REPORT/genome_validation.tsv"


### Summarize the validation results
echo "===== SNV validation samples ====="
tail -n +2 "$REPORT/SNV_validation.tsv" | cut -f1 | sort -u | wc -l

echo "===== Genome validation samples ====="
tail -n +2 "$REPORT/genome_validation.tsv" | cut -f1 | sort -u | wc -l

echo "===== Missing in SNV validation ====="
comm -23 <(sort "$LIST") \
<(tail -n +2 "$REPORT/SNV_validation.tsv" | cut -f1 | sort -u)

echo "===== Missing in genome validation ====="
comm -23 <(sort "$LIST") \
<(tail -n +2 "$REPORT/genome_validation.tsv" | cut -f1 | sort -u)
# Both counts are 21, and neither missing-sample check returns any output.

# Calculate the total number of variant positions compared:
awk -F '\t' '
NR>1 {
    n++
    total_sites += $2
    shared_sites += $4
    position_diff += $5+$6
    core_diff += $7+$8
}
END {
    printf "Samples: %d\n",n
    printf "Total variant positions: %.0f\n",total_sites
    printf "Shared positions: %.0f\n",shared_sites
    printf "Position discrepancies: %.0f\n",position_diff
    printf "Core-field discrepancies: %.0f\n",core_diff
}' "$REPORT/SNV_validation.tsv"
# Samples: 21
# Total variant positions: 2667944
# Shared positions: 2667944
# Position discrepancies: 0
# Core-field discrepancies: 0


# Calculate the total number of genome-level records compared:
awk -F '\t' '
NR>1 {
    n++
    genomes += $2
    snv_diff += $6
    sns_diff += $7
    breadth_diff += $8
    diversity_diff += $9
    coverage_diff += $10
}
END {
    printf "Samples: %d\n",n
    printf "Total genome records: %.0f\n",genomes
    printf "SNV_count differences: %.0f\n",snv_diff
    printf "SNS_count differences: %.0f\n",sns_diff
    printf "breadth_minCov differences: %.0f\n",breadth_diff
    printf "nucl_diversity differences: %.0f\n",diversity_diff
    printf "coverage differences: %.0f\n",coverage_diff
}' "$REPORT/genome_validation.tsv"
# Samples: 21
# Total genome records: 6246
# SNV_count differences: 0
# SNS_count differences: 0
# breadth_minCov differences: 0
# nucl_diversity differences: 0
# coverage differences: 0

### Step 5. Extract paired values for each genome for plotting
PAIRS="$REPORT/genome_pairs.tsv"

printf "sample\tgenome\tSNV_direct\tSNV_refilter\tSNS_direct\tSNS_refilter\tbreadth_direct\tbreadth_refilter\tdiversity_direct\tdiversity_refilter\tcoverage_direct\tcoverage_refilter\n" \
> "$PAIRS"

# Run
while IFS= read -r SAMPLE; do

A="$DIRECT/$SAMPLE/output/${SAMPLE}_genome_info.tsv"
B="$REFILTER/$SAMPLE/output/${SAMPLE}_genome_info.tsv"

awk -F '\t' -v OFS='\t' -v S="$SAMPLE" '

    FNR==1 {
        delete c
        for(i=1;i<=NF;i++) c[$i]=i
        next
    }

    FILENAME==ARGV[1] {
        g=$(c["genome"])

        snv[g]=$(c["SNV_count"])
        sns[g]=$(c["SNS_count"])
        breadth[g]=$(c["breadth_minCov"])
        diversity[g]=$(c["nucl_diversity"])
        coverage[g]=$(c["coverage"])
        seen[g]=1

        next
    }

    FILENAME==ARGV[2] {
        g=$(c["genome"])

        if (!(g in seen)) {
            print "Unmatched genome:",S,g > "/dev/stderr"
            next
        }

        print S,g, \
              snv[g],$(c["SNV_count"]), \
              sns[g],$(c["SNS_count"]), \
              breadth[g],$(c["breadth_minCov"]), \
              diversity[g],$(c["nucl_diversity"]), \
              coverage[g],$(c["coverage"])
    }

    ' "$A" "$B" >> "$PAIRS"

done < "$LIST"

# Check
head -n 5 "$PAIRS" | column -t -s $'\t'

echo "Total paired genome records:"
awk 'END{print NR-1}' "$PAIRS"

## Step 6. Generate the supplementary figure and supplementary table
command -v Rscript
# Expected: the path to Rscript

# Export the report path
export REPORT

# Run the entire R code block
Rscript - <<'RS'

report <- Sys.getenv("REPORT")

# 1. Read validation results
snv <- read.delim(file.path(report, "SNV_validation.tsv"),
                  check.names = FALSE)

genome <- read.delim(file.path(report, "genome_validation.tsv"),
                     check.names = FALSE)

pairs <- read.delim(file.path(report, "genome_pairs.tsv"),
                    check.names = FALSE)

# 2. Generate Supplementary Table
tab <- merge(snv, genome, by = "sample", sort = TRUE)

tab$position_Jaccard <- with(tab,
                             ifelse(direct_sites + refilter_sites - shared_sites > 0,
                                    shared_sites / (direct_sites + refilter_sites - shared_sites),
                                    1))

tab$status <- ifelse(with(tab,
                          position_only_direct == 0 &
                            position_only_refilter == 0 &
                            core_only_direct == 0 &
                            core_only_refilter == 0 &
                            genomes_direct == genomes_refilter &
                            only_direct == 0 &
                            only_refilter == 0 &
                            SNV_diff == 0 &
                            SNS_diff == 0 &
                            breadth_minCov_diff == 0 &
                            nucl_diversity_diff == 0 &
                            coverage_diff == 0 ),"PASS", "CHECK")

stopifnot(nrow(tab) == 21)
stopifnot(all(tab$status == "PASS"))
stopifnot(nrow(pairs) == sum(tab$genomes_direct))

write.table(tab,
            file.path(report, "Supplementary_Table_refilter_validation.tsv"),
            sep = "\t",
            quote = FALSE,
            row.names = FALSE)

# 3. Plotting function
parity_plot <- function(x, y, title, xlab, ylab,
                        log_transform = FALSE, note = "") {
  
  x <- as.numeric(x)
  y <- as.numeric(y)
  
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]
  
  if (log_transform) {
    x <- log10(x + 1)
    y <- log10(y + 1)
  }
  
  lim <- range(c(x, y))
  
  if (diff(lim) == 0) {
    pad <- max(abs(lim[1]) * 0.05, 0.001)
  } else {
    pad <- diff(lim) * 0.04
  }
  
  lim <- lim + c(-pad, pad)
  
  plot(x, y,
       type = "n",xlim = lim,ylim = lim,asp = 1,xlab = xlab,
       ylab = ylab,main = title,las = 1)
  
  abline(a = 0, b = 1, lty = 2, lwd = 1.5, col = "gray40")
  
  points(x, y,
         pch = 16,
         cex = 0.55,
         col = adjustcolor("#287FA0", alpha.f = 0.35))
  
  if (note == "") note <- paste("n =", length(x))
  
  mtext(note, side = 3, line = 0.2, cex = 0.75)
}

# 4. Four-panel supplementary figure
draw_figure <- function() {
  
  par(mfrow = c(2, 2),
      mar = c(4.5, 4.6, 3.5, 1.2),
      oma = c(0, 0, 2, 0),
      cex = 0.9)
  
  parity_plot(tab$direct_sites,
              tab$refilter_sites,
              "A  Variant positions per sample",
              "Direct profile (log10 sites + 1)",
              "Refilter (log10 sites + 1)",
              log_transform = TRUE,
              note = "21/21 samples: identical site sets")
  
  parity_plot(pairs$SNV_direct,
              pairs$SNV_refilter,
              "B  Genome-level SNV count",
              "Direct profile (log10 count + 1)",
              "Refilter (log10 count + 1)",
              log_transform = TRUE)
  
  parity_plot(pairs$breadth_direct,
              pairs$breadth_refilter,
              "C  Genome-level breadth_minCov",
              "Direct profile",
              "Refilter")
  
  parity_plot(pairs$diversity_direct,
              pairs$diversity_refilter,
              "D  Genome-level nucleotide diversity",
              "Direct profile",
              "Refilter")
  
  mtext("Validation of inStrain refiltering at 10x coverage / 10% frequency",
        outer = TRUE,
        font = 2,
        cex = 1.05)
}

# 5. Save PDF and PNG
pdf(file.path(report, "Supplementary_Figure_refilter_validation.pdf"),
    width = 10,
    height = 9,
    useDingbats = FALSE)

draw_figure()
dev.off()

png(file.path(report, "Supplementary_Figure_refilter_validation.png"),
    width = 3000,
    height = 2700,
    res = 300)

draw_figure()
dev.off()

# 6. Summary
cat("Validation samples:", nrow(tab), "\n")
cat("PASS:", sum(tab$status == "PASS"), "\n")
cat("Total variant positions:", sum(tab$direct_sites), "\n")
cat("Total paired genome records:", nrow(pairs), "\n")
cat("Position Jaccard range:",
    range(tab$position_Jaccard), "\n")
cat("Files saved in:", report, "\n")

RS

## Inspect Supplementary_Figure_refilter_validation.pdf
## and Supplementary_Figure_refilter_validation.png



############# Batch refiltering of all samples #######################
### Step 1. Set the environment and paths
conda activate instrain_refilter

ROOT="/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results"
SRC_ROOT="${ROOT}/instrain"
OUT_BASE="${ROOT}/instrain_refilter_10x_10pct_allsamples"
RECORD="${ROOT}/instrain_refilter_10x_10pct_record_file"
LOG_DIR="${RECORD}/instrain_refilter_10x_10pct_logs"
OK_DIR="${RECORD}/instrain_refilter_10x_10pct_success_markers"
SCRIPT="${ROOT}/check_20samples/refilter_profile.py"
GENES_FASTA="/mnt/data/ShuangPeng/Database/ELGG_representatives_2172/gene/reps.concat.genes.fixed.fna"

THREADS=4
JOBS=30

mkdir -p "$OUT_BASE" "$RECORD" "$LOG_DIR" "$OK_DIR"

export LC_ALL=C
export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export NUMEXPR_NUM_THREADS=1
export MALLOC_ARENA_MAX=2

# Check
python -c "from importlib.metadata import version; print(version('inStrain'))"

command -v parallel

ls -lh "$SCRIPT" "$GENES_FASTA"

python "$SCRIPT" --help >/dev/null
echo "Help exit code: $?"
# inStrain version: 1.12.0; help exit code: 0

# Record the software version and script checksum
python -c "from importlib.metadata import version; print(version('inStrain'))" \
> "$RECORD/instrain_version.txt"

sha256sum "$SCRIPT" > "$RECORD/refilter_script.sha256"

## Step 2. Scan all original inStrain profiles
ALL="${RECORD}/all_profile_candidates.tsv"

: > "$ALL"

for BATCH in "$SRC_ROOT"/bam_run* "$SRC_ROOT"/bam_rerun*; do

[ -d "$BATCH" ] || continue

case "${BATCH##*/}" in
*_record_file) continue ;;
esac

find "$BATCH" -mindepth 1 -maxdepth 1 \
-type d -name "*_kneaddata_paired_sorted" \
-printf '%f\t%p\n' >> "$ALL"

done

sort -t $'\t' -k1,1 -k2,2 "$ALL" -o "$ALL"

# Check
echo "===== All profile directories ====="
wc -l "$ALL"
head -n 10 "$ALL"
# 5897 samples

## Step 3. Check original profile completeness: inspect raw_data and key output files.
# Set paths
VALID="${RECORD}/valid_profiles.tsv"

INVALID="${RECORD}/incomplete_profiles.tsv"

: > "$VALID"
: > "$INVALID"

# Run
while IFS=$'\t' read -r SAMPLE SRC; do

if [[ -s "$SRC/raw_data/raw_snp_table.csv.gz" &&
        -s "$SRC/raw_data/covT.hd5" &&
        -s "$SRC/raw_data/clonT.hd5" &&
        -s "$SRC/raw_data/clonTR.hd5" &&
        -s "$SRC/raw_data/attributes.tsv" &&
        -s "$SRC/raw_data/cumulative_scaffold_table.csv.gz" &&
        -s "$SRC/output/${SAMPLE}_SNVs.tsv" &&
        -s "$SRC/output/${SAMPLE}_genome_info.tsv" &&
        -s "$SRC/output/${SAMPLE}_gene_info.tsv" ]]; then

printf "%s\t%s\n" "$SAMPLE" "$SRC" >> "$VALID"

else
  
  printf "%s\t%s\n" "$SAMPLE" "$SRC" >> "$INVALID"

fi

done < "$ALL"

# Summarize
echo "===== Profile QC ====="

echo "Total candidate directories:"
wc -l < "$ALL"

echo "Valid profiles:"
wc -l < "$VALID"

echo "Incomplete profiles:"
wc -l < "$INVALID"
# Total candidate directories: 5897
# Valid profiles: 5804
# Incomplete profiles: 93

# Inspect incomplete profiles
head -n 20 "$INVALID"
# Valid means that the key file-existence checks passed; it does not establish that refiltering will succeed.

## Check for multiple original profiles for the same sample
DUP="${RECORD}/duplicate_valid_samples.txt"

cut -f1 "$VALID" | sort | uniq -d > "$DUP"

# Check
echo "===== Duplicate valid profiles ====="

wc -l "$DUP"

cat "$DUP" | head -n 30
# Zero lines indicate that no duplicate samples were found among valid original profiles.

## Generate the final input manifest
MANIFEST="${RECORD}/refilter_all_samples_manifest.tsv"

if [ ! -s "$DUP" ]; then

cp "$VALID" "$MANIFEST"

echo "PASS: No duplicate valid profiles."

echo "Final number of samples:"
wc -l "$MANIFEST"

else
  
  echo "STOP: Duplicate profiles must be resolved first."

fi

# Check disk space
df -h "$OUT_BASE"

## Set run parameters and logs
# Use the validated Python environment
PYTHON="$(command -v python)"

# Export variables for GNU Parallel
export PYTHON SCRIPT OUT_BASE LOG_DIR GENES_FASTA THREADS OK_DIR

# Repeat Steps 4–7 only if an unfinished batch needs to be resumed.
# Before continuing, confirm that no refiltering jobs are running and the manifest is valid.
if [[ ! -s "$MANIFEST" || -s "$DUP" ]] || pgrep -u "$USER" -f '[r]efilter_profile.py' >/dev/null; then
echo "STOP: Check the manifest, duplicate samples or running refilter processes."
else
  ### Step 4. Create classification files for the current batch
  CLASS_ID=$(date +%Y%m%d_%H%M%S)

COMPLETED="${RECORD}/already_completed_${CLASS_ID}.tsv"
BLOCKED="${RECORD}/existing_incomplete_${CLASS_ID}.tsv"
PENDING="${RECORD}/pending_${CLASS_ID}.tsv"

: > "$COMPLETED"
: > "$BLOCKED"
: > "$PENDING"

### Classify all 5,804 samples
while IFS=$'\t' read -r SAMPLE SRC; do

TARGET="${OUT_BASE}/${SAMPLE}"
MARKER="${OK_DIR}/${SAMPLE}.ok"

if [[ -f "$MARKER" &&
        -s "$TARGET/output/${SAMPLE}_SNVs.tsv" &&
        -s "$TARGET/output/${SAMPLE}_genome_info.tsv" &&
        -s "$TARGET/output/${SAMPLE}_gene_info.tsv" ]]; then

# Already completed: retain the result
printf "%s\t%s\n" "$SAMPLE" "$SRC" >> "$COMPLETED"

elif [[ -e "$TARGET" || -e "$MARKER" ]]; then

# Output directory or marker exists, but success has not been confirmed
printf "%s\t%s\n" "$SAMPLE" "$SRC" >> "$BLOCKED"

else
  
  # No output directory: not yet started
  printf "%s\t%s\n" "$SAMPLE" "$SRC" >> "$PENDING"

fi

done < "$MANIFEST"
# This step only checks files and generates TSV lists; it does not delete, move or overwrite existing profiles.

## View the classification results
echo "===== Refilter classification ====="

echo "COMPLETED:"
wc -l < "$COMPLETED"

echo "BLOCKED:"
wc -l < "$BLOCKED"

echo "PENDING:"
wc -l < "$PENDING"

echo "TOTAL:"
cat "$COMPLETED" "$BLOCKED" "$PENDING" | wc -l
# Historical completed samples:3111
# Historical blocked samples:15
# Historical pending samples:2678
# Historical total:5804


### Step 5. Check whether blocked samples have .ok markers
echo "===== Blocked samples with success markers ====="

while IFS=$'\t' read -r SAMPLE SRC; do
if [ -e "$OK_DIR/${SAMPLE}.ok" ]; then
echo "$SAMPLE"
fi
done < "$BLOCKED"

### Create a new archive directory
ARCHIVE="${RECORD}/partial_profiles_$(date +%Y%m%d_%H%M%S)"
ARCHIVE_LOG="${ARCHIVE}/archive_log.tsv"

mkdir -p "$ARCHIVE"

printf "sample\toriginal_path\tarchive_path\n" > "$ARCHIVE_LOG"

echo "$ARCHIVE"

# Move incomplete output directories
MOVED=0
ERRORS=0

if pgrep -u "$USER" -f '[r]efilter_profile.py' >/dev/null ||
  ps -ww -u "$USER" -o args= | grep -q '[p]arallel.*refilter_jobs_'; then

echo "STOP: Refilter processes are still running."

else
  
  while IFS=$'\t' read -r SAMPLE SRC; do

TARGET="${OUT_BASE}/${SAMPLE}"
MARKER="${OK_DIR}/${SAMPLE}.ok"

if [ -e "$MARKER" ]; then
echo "ERROR: Success marker exists: $SAMPLE"
((ERRORS+=1))
continue
fi

if [ -d "$TARGET" ]; then

if mv -T -- "$TARGET" "$ARCHIVE/$SAMPLE"; then

printf "%s\t%s\t%s\n" \
"$SAMPLE" "$TARGET" "$ARCHIVE/$SAMPLE" \
>> "$ARCHIVE_LOG"

((MOVED+=1))

else
  echo "ERROR moving: $SAMPLE"
((ERRORS+=1))
fi

else
  echo "ERROR: Target directory not found: $SAMPLE"
((ERRORS+=1))
fi

done < "$BLOCKED"

echo "===== Archive summary ====="
echo "Moved: $MOVED"
echo "Errors: $ERRORS"
echo "Archive: $ARCHIVE"

fi

# Check archived directories
echo "Archived profiles:"
find "$ARCHIVE" -mindepth 1 -maxdepth 1 -type d | wc -l

echo "Success markers:"
find "$OK_DIR" -maxdepth 1 -type f -name "*.ok" | wc -l


# Combine blocked and pending samples into the next batch
NEXT_TODO="${RECORD}/sample_to_resume_${CLASS_ID}.tsv"
NEXT_BLOCKED="${RECORD}/samples_still_blocked_${CLASS_ID}.tsv"

if [[ "$ERRORS" -eq 0 &&
        "$MOVED" -eq $(wc -l < "$BLOCKED") ]]; then

cat "$BLOCKED" "$PENDING" > "$NEXT_TODO"
: > "$NEXT_BLOCKED"

echo "PASS: Resume list generated."

else
  
  echo "STOP: Some partial profiles were not archived."

fi
# Proceed only if PASS is displayed.

# View results
echo "===== Next batch preparation ====="

echo "Completed:"
wc -l < "$COMPLETED"

echo "Ready to resume:"
wc -l < "$NEXT_TODO"

echo "Still blocked:"
wc -l < "$NEXT_BLOCKED"

echo "Total:"
cat "$COMPLETED" "$NEXT_TODO" | wc -l

# Check for duplicate samples
echo "===== Duplicate samples ====="

cut -f1 "$NEXT_TODO" | sort | uniq -d

echo "===== Overlap with completed samples ====="

comm -12 \
<(cut -f1 "$COMPLETED" | sort -u) \
<(cut -f1 "$NEXT_TODO" | sort -u)



### Step 6. Dynamic parallel jobs
# Use a unique ID for each run
RUN_ID=$(date +%Y%m%d_%H%M%S)

# Create the dynamic parallel-job configuration file
JOBS_FILE="${RECORD}/parallel_jobs_${RUN_ID}.txt"

# Initially set 24 parallel jobs
printf '24\n' > "$JOBS_FILE"

# Record the configuration file path for adjustment from another terminal
echo "$JOBS_FILE" > "$RECORD/latest_jobs.path"

# Create a separate job log for this run
JOBLOG="${RECORD}/refilter_jobs_${RUN_ID}.tsv"

echo "$JOBLOG" > "$RECORD/latest_joblog.path"
echo "$NEXT_TODO" > "$RECORD/latest_todo.path"

# Create a separate directory for sample logs for this run
RUN_LOG_DIR="${LOG_DIR}/${RUN_ID}"

mkdir -p "$RUN_LOG_DIR"

export RUN_LOG_DIR

# View
echo "===== Batch configuration ====="
echo "JOBS file: $JOBS_FILE"
echo "Current JOBS: $(cat "$JOBS_FILE")"
echo "THREADS: $THREADS"
echo "Samples to run: $(wc -l < "$NEXT_TODO")"
echo "JOBLOG: $JOBLOG"

### Step 7. Start the refiltering jobs
## Run 10x/10% refiltering for all samples requiring processing

if [[ ! -s "$NEXT_TODO" || -s "$DUP" || -s "$NEXT_BLOCKED" ]]; then

echo "STOP: Check task list, duplicates or blocked targets."

elif [[ $(wc -l < "$NEXT_TODO") -ne \
        $(cut -f1 "$NEXT_TODO" | sort -u | wc -l) ]]; then

echo "STOP: Duplicate sample IDs in task list."

elif pgrep -u "$USER" -f '[r]efilter_profile.py' >/dev/null; then

echo "STOP: Existing refilter processes detected."

else
  
  echo "===== Starting $(wc -l < "$NEXT_TODO") inStrain refilter jobs ====="
echo "Dynamic JOBS: $(cat "$JOBS_FILE")"
echo "THREADS per job: $THREADS"

parallel \
-j "$JOBS_FILE" \
--memfree 20G \
--bar \
--colsep '\t' \
--joblog "$JOBLOG" \
'if [ -e "$OUT_BASE/{1}" ]; then
           echo "ERROR: Target exists: {1}" >&2
           exit 20
       fi

       "$PYTHON" "$SCRIPT" \
         -i "{2}" \
         -o "$OUT_BASE/{1}" \
         --min_cov 10 \
         --min_freq 0.10 \
         --original_min_cov 5 \
         --original_min_freq 0.05 \
         -g "$GENES_FASTA" \
         -p "$THREADS" \
         > "$RUN_LOG_DIR/{1}.refilter.log" 2>&1 &&

       test -s "$OUT_BASE/{1}/output/{1}_SNVs.tsv" &&
       test -s "$OUT_BASE/{1}/output/{1}_genome_info.tsv" &&
       test -s "$OUT_BASE/{1}/output/{1}_gene_info.tsv" &&

       touch "$OK_DIR/{1}.ok"' \
:::: "$NEXT_TODO"

BATCH_EXIT=$?
  
  echo ""
echo "===== Refilter batch finished ====="
echo "Batch exit code: $BATCH_EXIT"

awk -F '\t' '
    NR > 1 {
        total++
        if ($7 == 0 && $8 == 0) success++
        else failed++
    }
    END {
        print "Finished:", total+0
        print "Successful:", success+0
        print "Failed:", failed+0
    }' "$JOBLOG"

echo "===== Total successful output markers ====="
find "$OK_DIR" -maxdepth 1 -type f -name "*.ok" | wc -l

fi
# This command performs the following operations:
# - Read the two columns in NEXT_TODO: sample name and original profile path.
# - Run refilter_profile.py for each sample.
# - Write the new results to instrain_refilter_10x_10pct_allsamples/.
# - Record a separate log for each sample.
# - Create a .ok marker after successful execution and verification of core output files.
# - Continue processing other samples if an individual sample fails.
fi
#### Optional: Dynamically adjust JOBS
## Run in another terminal
# Locate the current configuration file
RECORD="/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain_refilter_10x_10pct_record_file"
JOBS_FILE=$(cat "$RECORD/latest_jobs.path")
cat "$JOBS_FILE"

# Adjust JOBS
printf '23\n' > "${JOBS_FILE}.tmp" &&
  mv -f "${JOBS_FILE}.tmp" "$JOBS_FILE"
cat "$JOBS_FILE"


### Count the distinct samples currently being processed:
echo "===== Actual running JOBS ====="

ps -ww -u "$USER" -o args= |
  awk '
/[r]efilter_profile[.]py/ && /instrain_refilter_10x_10pct_allsamples/ {
    for (i=1; i<=NF; i++) {
        if ($i=="-o" && i<NF) {
            sample=$(i+1)
            sub(/^.*\//, "", sample)
            running[sample]=1
            break
        }
    }
}
END {
    for (s in running) n++
    print "Currently running samples (JOBS):", n+0
}'


############### Check the progress of the current batch
JOBLOG=$(cat "$RECORD/latest_joblog.path")
NEXT_TODO=$(cat "$RECORD/latest_todo.path")

TOTAL=$(wc -l < "$NEXT_TODO")

awk -F '\t' -v total="$TOTAL" '
NR>1 {
    finished++
    if ($7==0 && $8==0) success++
    else failed++
}
END {
    print "===== Current batch progress ====="
    print "Total samples:", total
    print "Finished executions:", finished+0
    print "Successful executions:", success+0
    print "Failed executions:", failed+0
    print "Remaining (approx.):", total-finished
}' "$JOBLOG"


## Step 8. Check the number of sample directories
OUT_BASE="/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain_refilter_10x_10pct_allsamples"

find "$OUT_BASE" -mindepth 1 -maxdepth 1 -type d | wc -l
# 5804 files
## Check the number of successful and failed samples
RECORD="/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain_refilter_10x_10pct_record_file"

OK_DIR="${RECORD}/instrain_refilter_10x_10pct_success_markers"

echo "Successful samples:"
find "$OK_DIR" -maxdepth 1 -type f -name "*.ok" | wc -l
# Successful samples: 5774

## Identify directories without success markers:
OUT_BASE="/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain_refilter_10x_10pct_allsamples"

echo "===== Incomplete sample folders ====="

for d in "$OUT_BASE"/*/; do
sample=$(basename "$d")

if [ ! -f "$OK_DIR/${sample}.ok" ]; then
echo "$sample"
fi
done

# The following 30 samples failed:
# SRR5963417_1_kneaddata_paired_sorted
# SRR5963418_1_kneaddata_paired_sorted
# SRR5963423_1_kneaddata_paired_sorted
# SRR6277103_1_kneaddata_paired_sorted
# SRR6277105_1_kneaddata_paired_sorted
# SRR6277107_1_kneaddata_paired_sorted
# SRR6277108_1_kneaddata_paired_sorted
# SRR6277109_1_kneaddata_paired_sorted
# SRR6277110_1_kneaddata_paired_sorted
# SRR6277111_1_kneaddata_paired_sorted
# SRR6277112_1_kneaddata_paired_sorted
# SRR6277118_1_kneaddata_paired_sorted
# SRR6277125_1_kneaddata_paired_sorted
# SRR6277126_1_kneaddata_paired_sorted
# SRR6277127_1_kneaddata_paired_sorted
# SRR6277128_1_kneaddata_paired_sorted
# SRR6277129_1_kneaddata_paired_sorted
# SRR6277131_1_kneaddata_paired_sorted
# SRR6277138_1_kneaddata_paired_sorted
# SRR8692210_1_kneaddata_paired_sorted
# SRR8692213_1_kneaddata_paired_sorted
# SRR8692223_1_kneaddata_paired_sorted
# SRR8692225_1_kneaddata_paired_sorted
# SRR8692243_1_kneaddata_paired_sorted
# SRR8942358_1_kneaddata_paired_sorted
# SRR8942360_1_kneaddata_paired_sorted
# SRR8942361_1_kneaddata_paired_sorted
# SRR8942392_1_kneaddata_paired_sorted
# SRR8942413_1_kneaddata_paired_sorted
# SRR8942414_1_kneaddata_paired_sorted

## Inspect the output directories of these 30 samples
for d in "$OUT_BASE"/*/; do
sample=$(basename "$d")

if [ ! -f "$OK_DIR/${sample}.ok" ]; then
echo "===== $sample ====="

ls -lh "$d/output/" 2>/dev/null
fi
done
# These 30 failed samples had output directories but no visible final result files.

## Step 9. Move failed samples to instrain_refilter_10x_10pct_failed30samples without deleting them or including them in downstream analyses
# 1. Set paths
OUT_BASE="/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain_refilter_10x_10pct_allsamples"

FAILED_DIR="/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain_refilter_10x_10pct_failed30samples"

# 2. Identify incomplete samples
failed_samples=()

for d in "$OUT_BASE"/*/; do
[ -d "$d" ] || continue

sample=$(basename "$d")

if [ ! -s "$d/output/${sample}_SNVs.tsv" ] ||
  [ ! -s "$d/output/${sample}_genome_info.tsv" ] ||
  [ ! -s "$d/output/${sample}_gene_info.tsv" ]; then

failed_samples+=("$sample")
fi
done

echo "Number of incomplete samples: ${#failed_samples[@]}"

# 3. Move directories only after confirming that exactly 30 samples are incomplete
if [ "${#failed_samples[@]}" -eq 30 ]; then

mkdir -p "$FAILED_DIR"

for sample in "${failed_samples[@]}"; do
if [ -e "$FAILED_DIR/$sample" ]; then
echo "SKIPPED (destination exists): $sample"
else
  mv -- "$OUT_BASE/$sample" "$FAILED_DIR/"
echo "Moved: $sample"
fi
done

else
  echo "ERROR: Expected 30 incomplete samples. No folders moved."
fi

# 4. Check final directory counts
echo "===== Final check ====="

echo "Successful sample directories:"
find "$OUT_BASE" -mindepth 1 -maxdepth 1 -type d | wc -l

echo "Failed sample directories:"
find "$FAILED_DIR" -mindepth 1 -maxdepth 1 -type d 2>/dev/null | wc -l
# Expected: "===== Final check ====="
# Successful sample directories:5774
# Failed sample directories:30

# Rename the directory to distinguish the 5,774 successful profiles
if [[ $(find "$OUT_BASE" -mindepth 1 -maxdepth 1 -type d | wc -l) -eq 5774 &&
        $(find "$FAILED_DIR" -mindepth 1 -maxdepth 1 -type d | wc -l) -eq 30 &&
        ! -e "${OUT_BASE}_successful5774samples" ]]; then
mv -T -- "$OUT_BASE" "${OUT_BASE}_successful5774samples"
else
  echo "STOP: Check final counts or existing destination."
fi

find "${OUT_BASE}_successful5774samples/" \
-mindepth 1 -maxdepth 1 -type d | wc -l



######################## Merge all_samples.SNVs_refilter10x10pct.tsv
# 1. Set paths
BASE="/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results"

INPUT="${BASE}/instrain_refilter_10x_10pct_allsamples_successful5774samples"

OUT="${BASE}/final_result_refilter10x10pct_20261210"

mkdir -p "$OUT"

OUTFILE="${OUT}/all_samples.SNVs_refilter10x10pct.tsv"
TMPFILE="${OUTFILE}.tmp"

LOGFILE="${OUT}/SNVs_merge_errors.log"
REORDER_FILE="${OUT}/SNVs_reordered_samples.txt"
MISSING_FILE="${OUT}/SNVs_missing_annotation_samples.txt"
EMPTY_FILE="${OUT}/SNVs_empty_samples.txt"


# 2. Define the standardized header
SNV_HEADER=$'scaffold\tposition\tposition_coverage\tallele_count\tref_base\tcon_base\tvar_base\tref_freq\tcon_freq\tvar_freq\tA\tC\tT\tG\tgene\tmutation\tmutation_type\tcryptic\tclass'

printf "%s\tsample\tsample2\n" "$SNV_HEADER" > "$TMPFILE"

> "$LOGFILE"
> "$REORDER_FILE"
> "$MISSING_FILE"
> "$EMPTY_FILE"


# 3. Initialize counters
count=0
empty_count=0
missing_count=0
failed=0


# 4. Iterate over the 5774 samples
for d in "$INPUT"/*/; do

[ -d "$d" ] || continue

sample=$(basename "$d")
sample2="${sample%%_*}"

file="${d}output/${sample}_SNVs.tsv"
genome_file="${d}output/${sample}_genome_info.tsv"


# Check whether the file exists
if [ ! -s "$file" ]; then
echo "ERROR: Missing SNVs file: $sample" >> "$LOGFILE"
failed=1
break
fi


# 5. Check whether the file contains only an empty line
header=$(head -n 1 "$file" | tr -d '\r')

if [ -z "$header" ]; then

# Confirm that the file contains only one empty line
if [ "$(wc -l < "$file")" -ne 1 ]; then
echo "ERROR: Unexpected empty header: $sample" >> "$LOGFILE"
failed=1
break
fi

# Check that genome_info confirms the absence of SNVs
if [ ! -s "$genome_file" ]; then
echo "ERROR: Missing genome_info: $sample" >> "$LOGFILE"
failed=1
break
fi

awk -F'\t' '

        NR==1 {
            sub(/\r$/, "", $NF)

            for (i=1; i<=NF; i++) {
                if ($i=="SNV_count") col=i
            }

            if (!col) {
                print "ERROR: SNV_count column not found" > "/dev/stderr"
                exit 1
            }

            next
        }

        {
            if ($(col)+0 != 0) {
                print "ERROR: Nonzero SNV_count in empty SNV sample" > "/dev/stderr"
                exit 1
            }
        }

        ' "$genome_file" 2>> "$LOGFILE"

if [ $? -ne 0 ]; then
echo "ERROR: Empty SNV file inconsistent with genome_info: $sample" >> "$LOGFILE"
failed=1
break
fi

echo "$sample" >> "$EMPTY_FILE"

empty_count=$((empty_count+1))
count=$((count+1))

continue
fi


# 6. Check the number of header columns
columns=$(head -n 1 "$file" | awk -F'\t' '{print NF}')

if [ "$columns" -eq 16 ]; then
echo "$sample" >> "$MISSING_FILE"
missing_count=$((missing_count+1))
fi


# 7. Align data using the actual column names
awk -F'\t' \
-v expected="$SNV_HEADER" \
-v s1="$sample" \
-v s2="$sample2" \
-v reordered="$REORDER_FILE" '

    BEGIN {
        OFS="\t"
        n=split(expected, names, "\t")
    }

    NR==1 {
        sub(/\r$/, "", $NF)

        actual=NF

        if (actual!=19 && actual!=16) {
            print "ERROR: Unexpected number of columns: " FILENAME > "/dev/stderr"
            exit 1
        }

        # Record column positions using the actual column names
        for (i=1; i<=NF; i++) {

            if ($i in header) {
                print "ERROR: Duplicate column " $i " in " FILENAME > "/dev/stderr"
                exit 1
            }

            header[$i]=i
        }

        missing=0

        # Determine output order using the standardized column names
        for (i=1; i<=n; i++) {

            if (names[i] in header) {
                order[i]=header[names[i]]
            }

            else if (names[i]=="gene" ||
                     names[i]=="mutation" ||
                     names[i]=="mutation_type") {

                order[i]=0
                missing++
            }

            else {
                print "ERROR: Missing required column " names[i] " in " FILENAME > "/dev/stderr"
                exit 1
            }
        }

        # Allow only the gene, mutation and mutation_type fields to be missing
        if (missing != n-actual) {
            print "ERROR: Unexpected missing columns: " FILENAME > "/dev/stderr"
            exit 1
        }

        # Record samples with 19 columns in a different order
        if (actual==19 && $0!=expected) {
            print s1 >> reordered
        }

        next
    }

    {
        sub(/\r$/, "", $NF)

        if (NF!=actual) {
            print "ERROR: Incorrect field count at line " NR " in " FILENAME > "/dev/stderr"
            exit 1
        }

        # Generate data in the standardized column order
        row=""

        for (i=1; i<=n; i++) {

            if (order[i]==0) {
                value="NA"
            } else {
                value=$(order[i])
            }

            if (i==1) {
                row=value
            } else {
                row=row OFS value
            }
        }

        print row, s1, s2
    }

    ' "$file" >> "$TMPFILE" 2>> "$LOGFILE"


# 8. Check whether processing succeeded
if [ $? -ne 0 ]; then
echo "ERROR: Failed sample: $sample" >> "$LOGFILE"
failed=1
break
fi

count=$((count+1))

if (( count % 500 == 0 )); then
echo "SNVs processed: $count / 5774"
fi

done


# 9. Write the final output file
if [ "$failed" -eq 0 ] && [ "$count" -eq 5774 ]; then

mv "$TMPFILE" "$OUTFILE"

echo "======================================"
echo "SNVs merge completed"
echo "Total samples processed: $count"
echo "Empty SNV files: $empty_count"
echo "16-column SNV files: $missing_count"
echo "======================================"

else
  
  echo "ERROR: SNVs merge incomplete."
echo "Please check: $LOGFILE"

rm -f "$TMPFILE"

fi


### Check merged SNVs files
cd /mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/final_result_refilter10x10pct_20261210

# Check the file
ls -lh all_samples.SNVs_refilter10x10pct.tsv
# 156 G

# Check the total number of columns (expected: 21)
head -n 1 all_samples.SNVs_refilter10x10pct.tsv | awk -F'\t' '{print NF}'

# View the header and the first two data rows
head -n 3 all_samples.SNVs_refilter10x10pct.tsv | column -t

# Check counts of samples with non-standard files
wc -l SNVs_missing_annotation_samples.txt
wc -l SNVs_empty_samples.txt
wc -l SNVs_reordered_samples.txt

# Check for errors
cat SNVs_merge_errors.log

# SNVs_missing_annotation_samples.txt: 7 samples.
# SNVs_empty_samples.txt: 14 samples.
# Final merged SNV file: 21 columns.
# SNVs_merge_errors.log: No errors.
# SNVs.tsv files from 5,774 samples were successfully merged with no column-name matching errors.
### all_samples.SNVs_refilter10x10pct.tsv
### Path: /mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/final_result_refilter10x10pct_20261210



######################## Check genome_info.tsv headers

# 1. Set paths
BASE="/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results"

INPUT="${BASE}/instrain_refilter_10x_10pct_allsamples_successful5774samples"

OUT="${BASE}/final_result_refilter10x10pct_20261210"

mkdir -p "$OUT"

HEADER_CHECK="${OUT}/genome_info_header_column_check.tsv"

# 2. Check the number of columns for each sample
printf "sample\tcolumns\n" > "$HEADER_CHECK"

for d in "$INPUT"/*/; do

[ -d "$d" ] || continue

sample=$(basename "$d")
file="${d}output/${sample}_genome_info.tsv"

if [ -s "$file" ]; then

awk -F'\t' -v s="$sample" '
        NR==1 {
            print s "\t" NF
            exit
        }' "$file" >> "$HEADER_CHECK"

else
  
  printf "%s\tMISSING\n" "$sample" >> "$HEADER_CHECK"

fi

done

# 3. Count samples by number of columns
echo "===== Genome info column distribution ====="

cut -f2 "$HEADER_CHECK" | tail -n +2 | sort | uniq -c

# 4. List samples without 30 columns
echo "===== Samples with non-standard columns ====="

awk -F'\t' 'NR>1 && $2!=30 {print}' "$HEADER_CHECK"




################### Merge all_samples.genome_info_refilter10x10pct.tsv
# 1. Set paths
BASE="/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results"

INPUT="${BASE}/instrain_refilter_10x_10pct_allsamples_successful5774samples"

OUT="${BASE}/final_result_refilter10x10pct_20261210"

mkdir -p "$OUT"

OUTFILE="${OUT}/all_samples.genome_info_refilter10x10pct.tsv"
TMPFILE="${OUTFILE}.tmp"

LOGFILE="${OUT}/genome_info_merge_errors.log"
REORDER_FILE="${OUT}/genome_info_reordered_samples.txt"
MISSING_FILE="${OUT}/genome_info_missing_columns_samples.txt"


# 2. Define the standardized header
# Match the original all_samples.genome_info.tsv: 30 columns + sample + sample2

GENOME_HEADER=$'genome\tcoverage\tbreadth\tnucl_diversity\tlength\ttrue_scaffolds\tdetected_scaffolds\tcoverage_median\tcoverage_std\tcoverage_SEM\tbreadth_minCov\tbreadth_expected\tnucl_diversity_rarefied\tconANI_reference\tpopANI_reference\tiRep\tiRep_GC_corrected\tlinked_SNV_count\tSNV_distance_mean\tr2_mean\td_prime_mean\tconsensus_divergent_sites\tpopulation_divergent_sites\tSNS_count\tSNV_count\tfiltered_read_pair_count\treads_unfiltered_pairs\treads_mean_PID\treads_unfiltered_reads\tdivergent_site_count'

# Write the standardized header
printf "%s\tsample\tsample2\n" "$GENOME_HEADER" > "$TMPFILE"

> "$LOGFILE"
> "$REORDER_FILE"
> "$MISSING_FILE"


# 3. Initialize counters
count=0
failed=0


# 4. Iterate over the 5774 samples
for d in "$INPUT"/*/; do

[ -d "$d" ] || continue

sample=$(basename "$d")
sample2="${sample%%_*}"

file="${d}output/${sample}_genome_info.tsv"


# 5. Check whether the file exists
if [ ! -s "$file" ]; then

echo "ERROR: Missing or empty genome_info file: $sample" >> "$LOGFILE"

failed=1
break

fi


# 6. Align data using the actual column names
awk -F'\t' \
-v expected="$GENOME_HEADER" \
-v s1="$sample" \
-v s2="$sample2" \
-v reordered="$REORDER_FILE" \
-v missing_file="$MISSING_FILE" '

    BEGIN {
        OFS="\t"
        n=split(expected, names, "\t")
    }

    NR==1 {

        sub(/\r$/, "", $NF)

        actual=NF

        # Record actual column positions
        for (i=1; i<=NF; i++) {

            if ($i in header) {
                print "ERROR: Duplicate column " $i " in " FILENAME > "/dev/stderr"
                exit 1
            }

            header[$i]=i
        }

        # Check for missing columns
        missing=0

        for (i=1; i<=n; i++) {

            if (names[i] in header) {

                order[i]=header[names[i]]

            } else {

                print s1 "\t" names[i] >> missing_file

                print "ERROR: Missing column " names[i] " in " FILENAME > "/dev/stderr"

                missing++
            }
        }

        # Require all 30 original fields
        if (missing>0) {
            exit 1
        }

        # Check for unexpected extra columns
        if (actual!=n) {
            print "ERROR: Unexpected number of columns: " FILENAME > "/dev/stderr"
            exit 1
        }

        # Record samples with a different column order
        if ($0!=expected) {
            print s1 >> reordered
        }

        next
    }


    # Check the number of fields in each data row
    NF!=actual {

        print "ERROR: Incorrect field count at line " NR " in " FILENAME > "/dev/stderr"

        exit 1
    }


    # Output data in the standardized column order
    {

        sub(/\r$/, "", $NF)

        row=$(order[1])

        for (i=2; i<=n; i++) {

            row=row OFS $(order[i])

        }

        print row, s1, s2

    }

    ' "$file" >> "$TMPFILE" 2>> "$LOGFILE"


# 7. Check whether the current sample was processed successfully
if [ $? -ne 0 ]; then

echo "ERROR: Failed sample: $sample" >> "$LOGFILE"

failed=1
break

fi

count=$((count+1))


# 8. Display progress
if (( count % 500 == 0 )); then

echo "Genome info processed: $count / 5774"

fi

done


# 9. Write the final output file
if [ "$failed" -eq 0 ] && [ "$count" -eq 5774 ]; then

mv "$TMPFILE" "$OUTFILE"

echo "======================================"
echo "Genome info merge completed"
echo "Total samples processed: $count"
echo "======================================"

else
  
  echo "ERROR: Genome info merge incomplete."
echo "Please check: $LOGFILE"

rm -f "$TMPFILE"

fi


################################ Check merged genome_info file 
cd /mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/final_result_refilter10x10pct_20261210

# Check file size
ls -lh all_samples.genome_info_refilter10x10pct.tsv

# Check the total number of columns (expected: 32)
head -n 1 all_samples.genome_info_refilter10x10pct.tsv | awk -F'\t' '{print NF}'

# View the header and the first two data rows
head -n 3 all_samples.genome_info_refilter10x10pct.tsv | column -t

# Check samples with a different column order
wc -l genome_info_reordered_samples.txt

# Check for missing fields
wc -l genome_info_missing_columns_samples.txt

# Check for errors
cat genome_info_merge_errors.log



### Validate the consistency of trends under stringent parameters 

##### Supplementary Fig. S3e Microbial SNV rate and nucleotide diversity across all time points ############
all_samples.genome_info_refilter10x10pct.tsv #

library(tidyverse)

all_samples.genome_info_refilter10x10pct <- read_tsv(
  "all_samples.genome_info_refilter10x10pct.tsv",
  show_col_types = FALSE)
View(all_samples.genome_info_refilter10x10pct)

# Sample-level SNV rate 
# Calculate the SNV rate for each genome within a sample.
# Calculate the mean SNV rate across genomes for each sample.
colnames(all_samples.genome_info_refilter10x10pct)
table(all_samples.genome_info_refilter10x10pct$length==0)
table(all_samples.genome_info_refilter10x10pct$breadth_minCov==0)# Contains zero values
table(all_samples.genome_info_refilter10x10pct$SNV_count==0)# Contains zero values
snv_sample2_refilter10x10pct <- all_samples.genome_info_refilter10x10pct %>%
  mutate(SNV_rate = SNV_count/(length*breadth_minCov+ 1e-10))

View(snv_sample2_refilter10x10pct)

snv_sample3_refilter10x10pct <- snv_sample2_refilter10x10pct %>%
  group_by(sample2) %>%
  summarise(SNV_rate_mean = mean(SNV_rate),
            .groups = "drop")
snv_sample3_refilter10x10pct
table(snv_sample3_refilter10x10pct$SNV_rate_mean==0)


# Merge data
meta_final_refilter10x10pct <- meta_final %>%dplyr::select(-SNV_rate_mean)%>%
  left_join(snv_sample3_refilter10x10pct %>% dplyr::select(sample2, SNV_rate_mean), by = "sample2")
str(meta_final_refilter10x10pct)

## Plot: Time_new2 ~ SNV_rate_mean
str(meta_final_refilter10x10pct)
table(meta_final_refilter10x10pct$Time_new2)

meta_final_refilter10x10pct$Time_new2 <- factor(meta_final_refilter10x10pct$Time_new2)
table(meta_final_refilter10x10pct$Time_new2)
library(ggpubr)

my_com <- list(c("0","0.5"), c("0.5","1"), c("1","6"), c("6","12"), c("12","24"), c("24","36"))

my_col <- c("0"="#8c510a", "0.5"="#bf812d", "1"="#dfc27d", "6"="#c7eae5", "12"="#80cdc1", 
            "24"="#35978f", "36"="#01665e")

test_refilter10x10pct <- meta_final_refilter10x10pct %>% subset(!is.na(Time_new2)) %>% 
  subset(!is.na(SNV_rate_mean))%>%
  as.data.frame()
table(test_refilter10x10pct$Time_new2)

stat.test_refilter10x10pct <- compare_means(
  SNV_rate_mean ~ Time_new2,
  data = test_refilter10x10pct,
  method = "wilcox.test",
  p.adjust.method = "fdr",
  comparisons = my_com
)

# Keep only the predefined pairwise comparisons in my_com.
stat.test_refilter10x10pct <- stat.test_refilter10x10pct %>%
  filter(interaction(group1, group2, sep = "") %in%
           interaction(map_chr(my_com, 1), map_chr(my_com, 2), sep = ""))

# Add y.position values for each comparison on the log10 scale.
#stat.test_refilter10x10pct$y.position <- seq(0.005, 0.009, length.out = nrow(stat.test_refilter10x10pct))
stat.test_refilter10x10pct$y.position <- seq(0.00000001, 0.1, 
                                             length.out = nrow(stat.test_refilter10x10pct))


# Plot
table(test_refilter10x10pct$Time_new2)
p_snv_rate_overtime_refilter10x10pct <- test_refilter10x10pct %>%
  ggplot(aes(x = Time_new2, y = SNV_rate_mean)) +
  geom_jitter(aes(color = Time_new2), alpha = 0.5) +
  geom_boxplot(alpha = 0.1, outlier.shape = NA) +
  scale_y_log10() +
  stat_pvalue_manual(stat.test_refilter10x10pct, label = "p.adj", tip.length = 0.01, size = 2.5) +
  # ylim(0,0.1)+
  theme_bw() +
  scale_color_manual(values=my_col)+
  scale_fill_manual(values=my_col)+
  xlab("Chronological age (months)")+
  ylab("Microbial SNV rate (log10)")+
  theme(panel.grid = element_blank(), text = element_text(size = 11))
p_snv_rate_overtime_refilter10x10pct
# Save as 4.5 * 3.7




##### Supplementary Fig. S3g Temporal dynamics of microbial SNV rate and identification of developmental turning points #####

### Rate of change in SNV rate and identification of developmental turning points 

meta_final_refilter10x10pct#

colnames(meta_final_refilter10x10pct)
test_refilter10x10pct <- meta_final_refilter10x10pct %>% subset(!is.na(Time_new2)) %>% as.data.frame()
str(test_refilter10x10pct)
dim(test_refilter10x10pct)# 6047

test_refilter10x10pct$SNV_rate_mean
test_refilter10x10pct$DOL

# Fit GAM: SNV rate ~ smooth(age)
gam_model_refilter10x10pct <- mgcv::gam(SNV_rate_mean ~ s(DOL, bs = "cs"), data = test_refilter10x10pct)
# snv_richness

# First derivative of the smooth with a 95% CI
#remotes::install_github("gavinsimpson/gratia")
library("nanonext")
library("gratia")
library("mgcv")
derivs_refilter10x10pct <- gratia::derivatives(gam_model_refilter10x10pct, select = "s(DOL)", interval = "confidence")

# Compatibility check: handle possible column name differences across gratia versions.
nm_refilter10x10pct <- names(derivs_refilter10x10pct)
if ("derivative" %in% nm_refilter10x10pct)  names(derivs_refilter10x10pct)[names(derivs_refilter10x10pct) == "derivative"] <- ".derivative"
if ("lower" %in% nm_refilter10x10pct)       names(derivs_refilter10x10pct)[names(derivs_refilter10x10pct) == "lower"]      <- ".lower_ci"
if ("upper" %in% nm_refilter10x10pct)       names(derivs_refilter10x10pct)[names(derivs_refilter10x10pct) == "upper"]      <- ".upper_ci"

# Retain the relevant derivative data frame columns.
deriv_df_refilter10x10pct <- derivs_refilter10x10pct %>%dplyr::select(DOL, .derivative, .lower_ci, .upper_ci)

# Turning points:
# 1) Maximum positive rate of change, representing the fastest increase.
peak1_refilter10x10pct <- deriv_df_refilter10x10pct %>% slice_max(order_by = .derivative, n = 1)

# 2) Maximum negative rate of change, representing the fastest decrease.
peak3_refilter10x10pct <- deriv_df_refilter10x10pct %>% slice_min(order_by = .derivative, n = 1)

# 3) Stabilization point: derivative close to 0 with confidence interval crossing 0;
# choose the point with the smallest absolute derivative.
deriv_df_refilter10x10pct <- deriv_df_refilter10x10pct %>%
  mutate(abs_deriv = abs(.derivative))

stable_zone_refilter10x10pct <- deriv_df_refilter10x10pct %>%
  filter(.lower_ci < 0 & .upper_ci > 0) %>% 
  slice_min(abs_deriv, n = 1)

# Combine turning points.
turning_points_refilter10x10pct <- bind_rows(
  peak1_refilter10x10pct %>% mutate(type = "max increase"),
  stable_zone_refilter10x10pct %>% mutate(type = "stable"),
  peak3_refilter10x10pct %>% mutate(type = "max decrease")
)
View(data.frame(turning_points_refilter10x10pct))
print(turning_points_refilter10x10pct)
# SNV_rate
#  DOL   .derivative   .lower_ci   .upper_ci type             abs_deriv
#  35.2  0.0000560     0.0000401   0.0000718   max increase NA           
# 786.  0.0000000179 -0.00000167  0.00000171 stable        0.0000000179
#   0   -0.000171     -0.000195   -0.000148   max decrease NA           


# Plot the first derivative with shaded 95% CI and vertical lines at turning points.
p_GAM_SNVrate_turningpoint_prediction_refilter10x10pct <- ggplot(deriv_df_refilter10x10pct, 
                                                                 aes(x = DOL, y = .derivative)) +
  geom_line(color = "blue", size = 1) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), fill = "blue", alpha = 0.2) +
  geom_vline(data = turning_points_refilter10x10pct, aes(xintercept = DOL, color = type),
             linetype = "dashed", size = 1) +
  scale_color_manual(values = c("max increase" = "red",
                                "stable" = "orange",
                                "max decrease" = "green")) +
  scale_x_continuous(breaks = seq(0, max(test_refilter10x10pct$DOL, na.rm = TRUE), by = 12)) +
  labs(#title = "First derivative of SNV rate: three turning points",
    x = "Age (days)", 
    y = "Rate of change in SNV rate\t
       (d(SNV rate)/d(Age))", 
    color = "Turning Point") +
  # d(SNV rate)/d(Age) quantifies the instantaneous rate of change in SNV rate with age.
  theme_minimal(base_size = 11)+
  theme(legend.position = "top")+
  scale_x_continuous(
    breaks = seq(0, max(test_refilter10x10pct$DOL, na.rm = TRUE), by = 180),
    expand = expansion(mult = c(0.01, 0.01))) 
p_GAM_SNVrate_turningpoint_prediction_refilter10x10pct
# Save as 4 * 3.5

## Add chronological age in months 
p_GAM_SNVrate_turningpoint_prediction_refilter10x10pct <-
  p_GAM_SNVrate_turningpoint_prediction_refilter10x10pct +
  scale_x_continuous(
    breaks = c(0, 14, 30, 180, 360, 720, 1080),
    labels = c("0", "0.5", "1", "6", "12", "24", "36"),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  labs(x = "Chronological age (months)")

p_GAM_SNVrate_turningpoint_prediction_refilter10x10pct
# Save as 4 * 3.5









##### Supplementary Fig. S3f Microbial nucleotide diversity across all time points ############
# Sample-level nucleotide diversity
# Calculate sample-level nucleotide diversity from genome-level nucleotide diversity.
# Use a weighted mean across genomes for each sample.
colnames(all_samples.genome_info_refilter10x10pct)
table(all_samples.genome_info_refilter10x10pct$length==0)
table(all_samples.genome_info_refilter10x10pct$breadth_minCov==0)# Contains zero values
table(all_samples.genome_info_refilter10x10pct$SNV_count==0)# Contains zero values
table(all_samples.genome_info_refilter10x10pct$nucl_diversity==0)# Contains zero values
View(all_samples.genome_info_refilter10x10pct)
range(all_samples.genome_info_refilter10x10pct$coverage)
table(all_samples.genome_info_refilter10x10pct$coverage==0)
table(all_samples.genome_info_refilter10x10pct$coverage>1)
length(unique(all_samples.genome_info_refilter10x10pct$sample2))

snv_sample4_refilter10x10pct <- all_samples.genome_info_refilter10x10pct %>%
  subset(!is.na(nucl_diversity)) %>%
  mutate(eff_len = length * breadth_minCov * log10(coverage+1)) %>%
  group_by(sample2) %>%
  summarise(
    pi_sample = weighted.mean(nucl_diversity, w = eff_len, na.rm = TRUE),
    .groups = "drop"
  )

snv_sample4_refilter10x10pct
table(snv_sample4_refilter10x10pct$pi_sample==0)# T-1

# Merge data
meta_final_refilter10x10pct <- meta_final %>%dplyr::select(-pi_sample)%>%
  left_join(snv_sample4_refilter10x10pct %>% dplyr::select(sample2, pi_sample), by = "sample2")
str(meta_final_refilter10x10pct)

table(meta_final_refilter10x10pct$pi_sample==0 &meta_final_refilter10x10pct$SNV_rate_mean)


## Plot: Time_new2 ~ nucl_diversity_mean
str(meta_final_refilter10x10pct)
table(meta_final_refilter10x10pct$Time_new2)

meta_final_refilter10x10pct$Time_new2 <- factor(meta_final_refilter10x10pct$Time_new2,
                                                levels = c(0,0.5,1,6,12,24,36))
table(meta_final_refilter10x10pct$Time_new2)
library(ggpubr)

my_com <- list(c("0","0.5"), c("0.5","1"), c("1","6"), c("6","12"), c("12","24"), c("24","36"))
my_col <- c("0"="#8c510a", "0.5"="#bf812d", "1"="#dfc27d", "6"="#c7eae5", "12"="#80cdc1", 
            "24"="#35978f", "36"="#01665e")

test_refilter10x10pct <- meta_final_refilter10x10pct %>% subset(!is.na(Time_new2)) %>% 
  subset(!is.na(pi_sample))%>%as.data.frame()
table(test_refilter10x10pct$Time_new2)
stat.test_refilter10x10pct <- compare_means(
  pi_sample ~ Time_new2,
  data = test_refilter10x10pct,
  method = "wilcox.test",
  p.adjust.method = "fdr",
  comparisons = my_com
)

# Keep only the predefined pairwise comparisons in my_com.
stat.test_refilter10x10pct <- stat.test_refilter10x10pct %>%
  filter(interaction(group1, group2, sep = "") %in%
           interaction(map_chr(my_com, 1), map_chr(my_com, 2), sep = ""))

# Add y.position values for each comparison on the log10 scale.
#stat.test$y.position <- seq(0.2, 1, length.out = nrow(stat.test))
stat.test_refilter10x10pct$y.position <- seq(0.00000001, 0.1, 
                                             length.out = nrow(stat.test_refilter10x10pct))

# Plot
table(test_refilter10x10pct$Time_new2)
p_pi_nucl_diversity_overtime_refilter10x10pct <- ggplot(test_refilter10x10pct, aes(x = Time_new2, y = pi_sample)) +
  geom_jitter(aes(color = Time_new2), alpha = 0.5) +
  geom_boxplot(alpha = 0.1, outlier.shape = NA) +
  scale_y_log10() +
  stat_pvalue_manual(stat.test_refilter10x10pct, label = "p.adj", tip.length = 0.01, size = 2.5) +
  theme_bw() +
  scale_color_manual(values=my_col)+
  scale_fill_manual(values=my_col)+
  xlab("Chronological age (months)")+
  ylab("Weighted nucleotide diversity (log10)")+
  theme(panel.grid = element_blank(), text = element_text(size = 11))
p_pi_nucl_diversity_overtime_refilter10x10pct
# Save as 4.5 * 3.7

p_snv_rate_overtime_refilter10x10pct
p_pi_nucl_diversity_overtime_refilter10x10pct




##### Supplementary Fig. S3h Temporal dynamics of microbial nucleotide diversity and identification of developmental turning points #####

### Rate of change in nucleotide diversity and identification of developmental turning points 

meta_final_refilter10x10pct#

# Fit GAM: nucleotide diversity ~ smooth(age)
gam_model_refilter10x10pct <- mgcv::gam(pi_sample ~ s(DOL, bs = "cs"), data = test_refilter10x10pct)


# First derivative of the smooth with a 95% CI
#remotes::install_github("gavinsimpson/gratia")
derivs_refilter10x10pct <- gratia::derivatives(gam_model_refilter10x10pct, select = "s(DOL)", interval = "confidence")

# Compatibility check: handle possible column name differences across gratia versions.
nm_refilter10x10pct <- names(derivs_refilter10x10pct)
if ("derivative" %in% nm_refilter10x10pct)  names(derivs_refilter10x10pct)[names(derivs_refilter10x10pct) == "derivative"] <- ".derivative"
if ("lower" %in% nm_refilter10x10pct)       names(derivs_refilter10x10pct)[names(derivs_refilter10x10pct) == "lower"]      <- ".lower_ci"
if ("upper" %in% nm_refilter10x10pct)       names(derivs_refilter10x10pct)[names(derivs_refilter10x10pct) == "upper"]      <- ".upper_ci"

# Retain the relevant derivative data frame columns.
deriv_df_refilter10x10pct <- derivs_refilter10x10pct %>%dplyr::select(DOL, .derivative, .lower_ci, .upper_ci)

# Turning points:
# 1) Maximum positive rate of change, representing the fastest increase.
peak1_refilter10x10pct <- deriv_df_refilter10x10pct %>% slice_max(order_by = .derivative, n = 1)

# 2) Maximum negative rate of change, representing the fastest decrease.
peak3_refilter10x10pct <- deriv_df_refilter10x10pct %>% slice_min(order_by = .derivative, n = 1)

# 3) Stabilization point: derivative close to 0 with confidence interval crossing 0;
# choose the point with the smallest absolute derivative.
deriv_df_refilter10x10pct <- deriv_df_refilter10x10pct %>%
  mutate(abs_deriv = abs(.derivative))

stable_zone_refilter10x10pct <- deriv_df_refilter10x10pct %>%
  filter(.lower_ci < 0 & .upper_ci > 0) %>% 
  slice_min(abs_deriv, n = 1)

# Combine turning points.
turning_points_refilter10x10pct <- bind_rows(
  peak1_refilter10x10pct %>% mutate(type = "max increase"),
  stable_zone_refilter10x10pct %>% mutate(type = "stable"),
  peak3_refilter10x10pct %>% mutate(type = "max decrease")
)
View(data.frame(turning_points_refilter10x10pct))
print(turning_points_refilter10x10pct)
# pi----- nucleotide diversity
# DOL  .derivative   .lower_ci   .upper_ci type            abs_deriv
# 35.2  0.0000850     6.82e-5   1.02e-4    max increase    NA          
# 739.   -0.0000000890 -1.59e-6  1.41e-6   stable          8.90e-8
#   0   -0.000168    -1.92e-4   -1.43e-4   max decrease    NA      


# Plot the first derivative with shaded 95% CI and vertical lines at turning points.
p_GAM_nucl_diversity_turningpoint_prediction_refilter10x10pct <- ggplot(deriv_df_refilter10x10pct, 
                                                                        aes(x = DOL, y = .derivative)) +
  geom_line(color = "blue", size = 1) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), fill = "blue", alpha = 0.2) +
  geom_vline(data = turning_points_refilter10x10pct, aes(xintercept = DOL, color = type),
             linetype = "dashed", size = 1) +
  scale_color_manual(values = c("max increase" = "red",
                                "stable" = "orange",
                                "max decrease" = "green")) +
  scale_x_continuous(breaks = seq(0, max(test_refilter10x10pct$DOL, na.rm = TRUE), by = 12)) +
  labs(#title = "First derivative of nucleotide diversity: three turning points",
    x = "Age (days)", 
    y = "Rate of change in nucleotide diversity\t
       (d(Nucleotide diversity)/d(Age))", 
    color = "Turning Point") +
  # d(Nucleotide diversity)/d(Age) quantifies the instantaneous rate of change in nucleotide diversity with age.
  theme_minimal(base_size = 11)+
  theme(legend.position = "top")+
  scale_x_continuous(
    breaks = seq(0, max(test_refilter10x10pct$DOL, na.rm = TRUE), by = 180),
    expand = expansion(mult = c(0.01, 0.01))) 
p_GAM_nucl_diversity_turningpoint_prediction_refilter10x10pct
# Save as 4 * 3.5

## Add chronological age in months 
p_GAM_nucl_diversity_turningpoint_prediction_refilter10x10pct <-
  p_GAM_nucl_diversity_turningpoint_prediction_refilter10x10pct +
  scale_x_continuous(
    breaks = c(0, 14, 30, 180, 360, 720, 1080),
    labels = c("0", "0.5", "1", "6", "12", "24", "36"),
    expand = expansion(mult = c(0.01, 0.01))
  ) +
  labs(x = "Chronological age (months)")

p_GAM_nucl_diversity_turningpoint_prediction_refilter10x10pct
# Save as 4 * 3.5

p_GAM_SNVrate_turningpoint_prediction_refilter10x10pct # 786 days
p_GAM_nucl_diversity_turningpoint_prediction_refilter10x10pct # 739 days



### Check the duration of increasing intervals
# Extract previously calculated derivatives
snv_deriv_refilter10x10pct <- p_GAM_SNVrate_turningpoint_prediction_refilter10x10pct$data
pi_deriv_refilter10x10pct  <- p_GAM_nucl_diversity_turningpoint_prediction_refilter10x10pct$data

# Function: identify continuous increasing intervals
find_increasing_intervals <- function(df, significant = FALSE) {
  
  df <- df %>%
    arrange(DOL) %>%
    mutate(increasing = if (significant) {
      .lower_ci > 0
    } else {
      .derivative > 0
    },
    increasing = !is.na(increasing) & increasing,
    block = cumsum(increasing != lag(increasing, default = first(increasing))))
  
  df %>%
    filter(increasing) %>%
    group_by(block) %>%
    summarise(start_day = min(DOL),
              end_day = max(DOL),
              start_month = start_day / 30.4375,
              end_month = end_day / 30.4375,
              .groups = "drop" ) %>%
    select(-block)
}

# SNV rate: estimated increasing intervals
find_increasing_intervals(snv_deriv_refilter10x10pct)

# SNV rate: statistically supported increasing intervals
find_increasing_intervals(snv_deriv_refilter10x10pct, significant = TRUE)

# Nucleotide diversity: estimated increasing intervals
find_increasing_intervals(pi_deriv_refilter10x10pct)

# Nucleotide diversity: statistically supported increasing intervals
find_increasing_intervals(pi_deriv_refilter10x10pct, significant = TRUE)




##### Supplementary Fig. S4: Microbial SNV rate across fine-scale time points ############

#### Test 
### Step 1. Calculate sample-level SNV rate and nucleotide diversity
library(tidyverse)
library(ggpubr)
library(writexl)

### Read inStrain genome information
all_samples.genome_info <- read_tsv("all_samples.genome_info.tsv",
                                    show_col_types = FALSE)

### Calculate sample-level SNV rate
snv_sample3 <- all_samples.genome_info %>%
  mutate(SNV_rate = SNV_count / (length * breadth_minCov + 1e-10)) %>%
  group_by(sample2) %>%
  summarise(SNV_rate_mean = mean(SNV_rate),.groups = "drop" )

### Calculate sample-level nucleotide diversity
snv_sample4 <- all_samples.genome_info %>%
  filter(!is.na(nucl_diversity)) %>%
  mutate(eff_len = length * breadth_minCov * log10(coverage + 1)) %>%
  group_by(sample2) %>%
  summarise(pi_sample = weighted.mean(nucl_diversity,w = eff_len,na.rm = TRUE),.groups = "drop")

### Merge with metadata
# Remove previously calculated columns to avoid duplicate names
meta_final <- meta_final %>%
  select(-any_of(c("SNV_rate_mean", "pi_sample"))) %>%
  left_join(snv_sample3, by = "sample2") %>%
  left_join(snv_sample4, by = "sample2")

### Check
dim(meta_final)
summary(meta_final$SNV_rate_mean)
summary(meta_final$pi_sample)


### Step 2. Define age categories, comparisons and colors
### Age categories
age_levels <- c("0", "0.5", "1", "3", "6","12", "18", "24", "30", "36")

meta_final$Time_new <- factor(as.character(meta_final$Time_new),
                              levels = age_levels)

table(meta_final$Time_new)

### Adjacent age comparisons
my_com <- list(
  c("0", "0.5"),
  c("0.5", "1"),
  c("1", "3"),
  c("3", "6"),
  c("6", "12"),
  c("12", "18"),
  c("18", "24"),
  c("24", "30"),
  c("30", "36")
)

### Age colors
my_col <- c(
  "0"    = "#8c510a",
  "0.5"  = "#bf812d",
  "1"    = "#dfc27d",
  "3"    = "#a6dba0",
  "6"    = "#c7eae5",
  "12"   = "#80cdc1",
  "18"   = "#5ab4ac",
  "24"   = "#35978f",
  "30"   = "#1b756c",
  "36"   = "#01665e"
)

### Identify adjacent comparisons
comparison_pairs <- map_chr(my_com,
                            ~paste(.x, collapse = "|"))


### Step 3. Fig. 2a: Microbial SNV rate across 10 age categories
### Prepare data
test_snv <- meta_final %>%
  filter(!is.na(Time_new),
         !is.na(SNV_rate_mean)) %>%
  as.data.frame()
table(test_snv$Time_new)

### Wilcoxon tests
stat_snv <- compare_means(SNV_rate_mean ~ Time_new,data = test_snv,
                          method = "wilcox.test",p.adjust.method = "fdr")

### Keep adjacent comparisons
stat_snv <- stat_snv %>%
  filter(paste(group1, group2, sep = "|") %in% comparison_pairs)

### Set significance bracket positions
y_anchor_snv <- max(test_snv$SNV_rate_mean,na.rm = TRUE)

stat_snv <- stat_snv %>%
  arrange(match(group1, levels(test_snv$Time_new))) %>%
  mutate(x_start = match(group1, levels(test_snv$Time_new)),
         x_end = match(group2, levels(test_snv$Time_new)),
         y.position = 0.18 * 10^(0.06 * (row_number() - 1)),
         y_tip = y.position / 1.1,
         y_text = y.position * 1.2,
         label = signif(p.adj, 3))

### Plot
table(test_snv$Time_new2)
p_snv_rate_overtime_10points <- ggplot(test_snv,
                                       aes(x = Time_new, y = SNV_rate_mean)) +
  geom_jitter(aes(color = Time_new), alpha = 0.5) +
  geom_boxplot(alpha = 0.1, outlier.shape = NA) +
  
  # Horizontal brackets
  geom_segment(data = stat_snv,
               aes(x = x_start, xend = x_end,
                   y = y.position, yend = y.position),
               inherit.aes = FALSE) +
  
  # Left bracket tips
  geom_segment(data = stat_snv,
               aes(x = x_start, xend = x_start,
                   y = y_tip, yend = y.position),
               inherit.aes = FALSE) +
  
  # Right bracket tips
  geom_segment(data = stat_snv,
               aes(x = x_end, xend = x_end,
                   y = y_tip, yend = y.position),
               inherit.aes = FALSE) +
  
  # P-value labels
  geom_text(data = stat_snv,
            aes(x = (x_start + x_end) / 2,
                y = y_text, label = label),
            inherit.aes = FALSE,
            size = 2.5) +
  
  scale_y_log10() +
  coord_cartesian(ylim = c(NA, 1e+00)) +
  scale_color_manual(values = my_col) +
  scale_fill_manual(values = my_col) +
  labs(x = "Chronological age (months)",
       y = "Microbial SNV rate (log10)") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        text = element_text(size = 11))
p_snv_rate_overtime_10points
# Save as 6 * 3.7




### Step 4. Fig. 2b: Nucleotide diversity across 10 age categories
### Prepare data
test_pi <- meta_final %>%
  filter(!is.na(Time_new),
         is.finite(pi_sample)) %>%
  as.data.frame()

### Wilcoxon tests
stat_pi <- compare_means(
  pi_sample ~ Time_new,
  data = test_pi,
  method = "wilcox.test",
  p.adjust.method = "fdr")

### Keep adjacent comparisons
stat_pi <- stat_pi %>%
  filter(paste(group1, group2, sep = "|") %in% comparison_pairs)

### Set significance bracket positions
y_anchor_pi <- max(test_pi$pi_sample,na.rm = TRUE)

stat_pi$y.position <- y_anchor_pi *
  10^(0.10 * seq_len(nrow(stat_pi)))

### Plot
p_pi_nucl_diversity_overtime <- ggplot(test_pi,
                                       aes(x = Time_new, y = pi_sample)) +
  geom_jitter(aes(color = Time_new),
              alpha = 0.5) +
  geom_boxplot(alpha = 0.1,
               outlier.shape = NA) +
  scale_y_log10() +
  stat_pvalue_manual(stat_pi,
                     label = "p.adj",
                     tip.length = 0.01,
                     size = 2.5) +
  scale_color_manual(values = my_col) +
  scale_fill_manual(values = my_col) +
  labs(x = "Chronological age (months)",
       y = "Weighted nucleotide diversity (log10)") +
  theme_bw() +
  theme(panel.grid = element_blank(),
        text = element_text(size = 11))
p_pi_nucl_diversity_overtime




##### Supplementary Fig. S4a: Microbial SNV rate across 14 age categories ############

### Fig. S4: Zoom-in on 0–12 months 

# STEP 1. Extract samples from 0–12 months and define finer age categories

library(tidyverse)
library(ggpubr)
library(patchwork)

meta_final #
colnames(meta_final)

# Age categories
age_levels_zoom <- c("0", "0.5", "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12")

# Reassign samples based on DOL
meta_zoom <- meta_final %>%
  mutate(DOL = as.numeric(as.character(DOL)),
         Age_zoom = case_when(
           DOL >= 0   & DOL <= 1   ~ "0",
           DOL > 1    & DOL <= 14  ~ "0.5",
           DOL > 14   & DOL <= 30  ~ "1",
           DOL > 30   & DOL <= 60  ~ "2",
           DOL > 60   & DOL <= 90  ~ "3",
           DOL > 90   & DOL <= 120 ~ "4",
           DOL > 120  & DOL <= 150 ~ "5",
           DOL > 150  & DOL <= 180 ~ "6",
           DOL > 180  & DOL <= 210 ~ "7",
           DOL > 210  & DOL <= 240 ~ "8",
           DOL > 240  & DOL <= 270 ~ "9",
           DOL > 270  & DOL <= 300 ~ "10",
           DOL > 300  & DOL <= 330 ~ "11",
           DOL > 330  & DOL <= 360 ~ "12",
           TRUE ~ NA_character_),
         
         Age_zoom = factor(Age_zoom,levels = age_levels_zoom)) %>%
  filter(!is.na(Age_zoom))

meta_zoom #
table(meta_zoom$Age_zoom)


# STEP 2. Check sample counts
age_counts <- meta_zoom %>%
  group_by(Age_zoom) %>%
  summarise(n_samples = n_distinct(sample2),
            n_SNV_rate = sum(is.finite(SNV_rate_mean)),
            n_nucleotide_diversity = sum(is.finite(pi_sample)),
            .groups = "drop")
age_counts


# STEP 3. Define adjacent age-category comparisons
my_com_zoom <- tibble(group1 = head(age_levels_zoom, -1),
                      group2 = tail(age_levels_zoom, -1))

my_com_zoom

# STEP 4. Define colors
# Existing Fig. 2 colors are retained where possible.
my_col_zoom <- c(
  # 0–2 months
  "0"   = "#8c510a",
  "0.5" = "#bf812d",
  "1"   = "#dfc27d",
  "2"   = "#f0d89c",
  
  # 3–6 months
  "3"   = "#6d4c91",
  "4"   = "#9575b8",
  "5"   = "#bba3d1",
  "6"   = "#d8cbe5",
  
  # 7–12 months
  "7"   = "#c6e8e2",
  "8"   = "#a2d9cf",
  "9"   = "#7bc8bc",
  "10"  = "#55b3a5",
  "11"  = "#329b8b",
  "12"  = "#187a72"
)

# STEP 5. Wilcoxon tests with BH adjustment
# Adjust only the thirteen predefined adjacent comparisons
# separately for each microbial diversity metric.


### Fig. S4a: SNV rate
# SNV rate: Wilcoxon tests
stat_snv_zoom <- my_com_zoom %>%
  mutate(p = map2_dbl(group1, group2, ~ wilcox.test(
    meta_zoom$SNV_rate_mean[as.character(meta_zoom$Age_zoom) == .x &
                              is.finite(meta_zoom$SNV_rate_mean)],
    meta_zoom$SNV_rate_mean[as.character(meta_zoom$Age_zoom) == .y &
                              is.finite(meta_zoom$SNV_rate_mean)],exact = FALSE)$p.value)) %>%
  mutate(p.adj = p.adjust(p, method = "BH"),
         significance = case_when(p.adj < 0.001 ~ "***",
                                  p.adj < 0.01  ~ "**",
                                  p.adj < 0.05  ~ "*",
                                  TRUE ~ "ns"),
         p_display = case_when(p.adj < 0.001 ~ formatC(p.adj, format = "e", digits = 1),
                               TRUE ~ sprintf("%.3f", p.adj) ),
         label = paste0(significance, "\n", p_display))
stat_snv_zoom

# STEP 6. SNV rate: Set P-value positions.
# Plot data
plot_snv_zoom <- meta_zoom %>%
  filter(is.finite(SNV_rate_mean),
         SNV_rate_mean > 0)

# Y-axis range
#y_low_snv <- quantile(plot_snv_zoom$SNV_rate_mean, 0.005, na.rm = TRUE) * 0.75

y_anchor_snv <- quantile(plot_snv_zoom$SNV_rate_mean, 0.99, na.rm = TRUE) * 1.12

# P-value height pattern
# First half rises, second half descends
height_pattern <- c(0, 1, 2, 3, 4, 5, 6, 5, 4, 3, 2, 1, 0)

# Bracket and label positions
stat_snv_plot <- stat_snv_zoom %>%
  mutate(x_start = match(group1, age_levels_zoom),
         x_end = match(group2, age_levels_zoom),
         
         y.position = y_anchor_snv *
           10^(0.065 * height_pattern)*2.7,
         
         y_tip = y.position / 1.035,
         y_text = y.position * 1.10)

#y_upper_snv <- max(stat_snv_plot$y_text, na.rm = TRUE) * 1.25

stat_snv_plot



# STEP 7. Plot SNV rate
p_snv_rate_zoom <- ggplot(plot_snv_zoom,
                          aes(x = Age_zoom, y = SNV_rate_mean)) +
  
  # Scatter points
  geom_jitter(aes(color = Age_zoom),
              width = 0.16,alpha = 0.35,size = 0.8) +
  
  # Boxplot
  geom_boxplot( aes(fill = Age_zoom),
                width = 0.55,alpha = 0.35,outlier.shape = NA,color = "black",linewidth = 0.35) +
  
  scale_color_manual(values = my_col_zoom) +
  scale_fill_manual(values = my_col_zoom) +
  
  # Horizontal significance brackets
  geom_segment(data = stat_snv_plot,
               aes(x = x_start,xend = x_end,
                   y = y.position,yend = y.position),
               inherit.aes = FALSE,linewidth = 0.3 ) +
  
  # Left bracket tips
  geom_segment(data = stat_snv_plot,
               aes(x = x_start,xend = x_start,
                   y = y_tip,yend = y.position),
               inherit.aes = FALSE,
               linewidth = 0.3) +
  
  # Right bracket tips
  geom_segment(data = stat_snv_plot,
               aes(x = x_end,xend = x_end,
                   y = y_tip,yend = y.position),
               inherit.aes = FALSE,linewidth = 0.3) +
  
  # Adjusted P-values
  geom_text(data = stat_snv_plot,
            aes(x = (x_start + x_end) / 2,y = y_text,label = label),
            inherit.aes = FALSE,size = 2.7,lineheight = 0.85,vjust = 0) +
  
  scale_y_log10() +
  
  labs(x = "Chronological age (months)",
       y = "Microbial SNV rate (log10)") +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(),
        legend.position = "none",
        axis.text = element_text(color = "black"),
        axis.title = element_text(size = 12),
        panel.border = element_rect(
          color = "black",
          linewidth = 0.4))
p_snv_rate_zoom




##### Supplementary Fig. S4b: Nucleotide diversity across 14 age categories ############

### Fig. S4b: Nucleotide diversity
# Wilcoxon tests
stat_pi_zoom <- my_com_zoom %>%
  mutate(p = map2_dbl(group1, group2, ~ wilcox.test(
    meta_zoom$pi_sample[
      as.character(meta_zoom$Age_zoom) == .x &
        is.finite(meta_zoom$pi_sample)],
    meta_zoom$pi_sample[
      as.character(meta_zoom$Age_zoom) == .y &
        is.finite(meta_zoom$pi_sample)],
    exact = FALSE)$p.value)) %>%
  mutate(p.adj = p.adjust(p, method = "BH"),
         significance = case_when(p.adj < 0.001 ~ "***",
                                  p.adj < 0.01  ~ "**",
                                  p.adj < 0.05  ~ "*",
                                  TRUE ~ "ns"),
         p_display = case_when(p.adj < 0.001 ~ formatC(p.adj, format = "e", digits = 1),
                               TRUE ~ sprintf("%.3f", p.adj)),
         label = paste0(significance, "\n", p_display))
stat_pi_zoom

# Plot data
plot_pi_zoom <- meta_zoom %>%
  filter(is.finite(pi_sample),pi_sample > 0)

# Y-axis range
#y_low_pi <- quantile(plot_pi_zoom$pi_sample, 0.005, na.rm = TRUE) * 0.75

y_anchor_pi <- quantile(plot_pi_zoom$pi_sample, 0.99, na.rm = TRUE) * 1.12

# P-value positions
stat_pi_plot <- stat_pi_zoom %>%
  mutate(x_start = match(group1, age_levels_zoom),
         x_end = match(group2, age_levels_zoom),
         
         y.position = y_anchor_pi *
           10^(0.045 * height_pattern)*1.7,
         
         y_tip = y.position / 1.035,
         y_text = y.position * 1.10)

#y_upper_pi <- max(stat_pi_plot$y_text, na.rm = TRUE) * 1.25

stat_pi_plot



## Plot nucleotide diversity
p_pi_zoom <- ggplot(plot_pi_zoom,
                    aes(x = Age_zoom, y = pi_sample)) +
  
  # Scatter points
  geom_jitter(aes(color = Age_zoom),
              width = 0.16,alpha = 0.35,size = 0.8) +
  
  # Boxplot
  geom_boxplot(aes(fill = Age_zoom),
               width = 0.55,alpha = 0.35,outlier.shape = NA,
               color = "black",linewidth = 0.35) +
  
  scale_color_manual(values = my_col_zoom) +
  scale_fill_manual(values = my_col_zoom) +
  
  # Horizontal significance brackets
  geom_segment(data = stat_pi_plot,
               aes(x = x_start,xend = x_end,
                   y = y.position,yend = y.position),
               inherit.aes = FALSE,
               linewidth = 0.3) +
  
  # Left bracket tips
  geom_segment(data = stat_pi_plot,
               aes(x = x_start,xend = x_start,
                   y = y_tip,yend = y.position),
               inherit.aes = FALSE,linewidth = 0.3) +
  
  # Right bracket tips
  geom_segment(data = stat_pi_plot,
               aes(x = x_end,xend = x_end,
                   y = y_tip,yend = y.position),
               inherit.aes = FALSE,linewidth = 0.3) +
  
  # Adjusted P-values
  geom_text(data = stat_pi_plot,
            aes(x = (x_start + x_end) / 2,y = y_text,label = label),
            inherit.aes = FALSE,size = 2.7,lineheight = 0.85,vjust = 0) +
  scale_y_log10() +
  labs(x = "Chronological age (months)",
       y = "Nucleotide diversity (log10)") +
  
  theme_bw(base_size = 12) +
  
  theme(panel.grid = element_blank(),
        legend.position = "none",
        axis.text = element_text(color = "black"),
        axis.title = element_text(size = 12),
        panel.border = element_rect(color = "black",
                                    linewidth = 0.4))
p_pi_zoom

## Combine the plots
p_figS4ab_zoom <- p_snv_rate_zoom +
  p_pi_zoom +
  plot_layout(nrow = 2)

p_figS4ab_zoom
# Save as 6 * 7.5




##### Supplementary Fig. S5: Sequencing depth across age categories ############

### On the Linux server
### Step 1: Set paths and generate the FASTQ file list
# Working directory
WORK=/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain/final_result_20260105

# FASTQ directory
FASTQ=/mnt/data/public_data/fastq

# Output directory
OUT=$WORK/sequencing_depth
mkdir -p "$OUT"

# Generate a list of all FASTQ files:
find "$FASTQ" -type f \
-name "*.fastq.gz" \
! -path "$FASTQ/mother/*" \
! -path "$FASTQ/NEC/*" \
! -path "$FASTQ/data_note/*" \
! -path "$FASTQ/data_more/*" \
| sort > "$OUT/all_fastq_files.txt"


# Extract paired FASTQ files for analysis based on the specified naming pattern:
grep -E '_1_kneaddata_paired_sorted_[12]\.fastq\.gz$' \
"$OUT/all_fastq_files.txt" \
> "$OUT/fastq_file_list.txt"

## Check
# Count the total number of FASTQ files
wc -l "$OUT/all_fastq_files.txt" "$OUT/fastq_file_list.txt"

# View the first 10 files
head "$OUT/fastq_file_list.txt"

# Check the number of cohorts
awk -F/ '{print $(NF-1)}' "$OUT/fastq_file_list.txt" \
| sort -u | wc -l

# Check for FASTQ files that do not match the specified naming pattern
grep -Ev '_1_kneaddata_paired_sorted_[12]\.fastq\.gz$' \
"$OUT/all_fastq_files.txt" | head -20



### Step 2: Run SeqKit to calculate sequencing depth

# Process all FASTQ files:
nohup seqkit stats -T -j 2 \
--infile-list "$OUT/fastq_file_list.txt" \
> "$OUT/fastq_file_stats.tsv" \
2> "$OUT/seqkit.log" &
  # seqkit stats	Read FASTA/FASTQ files and report num_seqs (number of sequences), sum_len (total sequence length), and avg_len (mean sequence length)
  # -T	Output a tab-separated table
  # -j 2	Use 2 threads
  # --infile-list	Read the list of FASTQ file paths from the specified text file
  # >	Write standard output to the TSV file
  # 2>	Write standard error to the log file
  # &	Run the command in the shell background
  
  # This command runs in the background and continues running after the terminal is closed.
  # num_seqs: Number of reads.
  # sum_len: Total number of bases in bp.
  # avg_len: Mean read length.
  
  
  # Check progress:
  tail "$OUT/seqkit.log"
wc -l "$OUT/fastq_file_stats.tsv"


### In R
# "D:/3_Projects/2_Children_jaundice/3_R_analysis/fastq_file_stats.tsv"

# Read FASTQ statistics and calculate sample-level sequencing depth
fastq_stats <- read_tsv("D:/3_Projects/2_Children_jaundice/3_R_analysis/fastq_file_stats.tsv",
                        show_col_types = FALSE) %>%
  mutate(cohort = basename(dirname(file)),
         sample2 = sub("_1_kneaddata_paired_sorted_[12]\\.fastq\\.gz$", "",
                       basename(file)),
         mate = sub(".*_1_kneaddata_paired_sorted_([12])\\.fastq\\.gz$",
                    "\\1", basename(file)))

### Compare R1 and R2 sequencing statistics
pair_QC <- fastq_stats %>%
  group_by(cohort, sample2) %>%
  summarise(reads_R1 = sum(num_seqs[mate == "1"]),
            reads_R2 = sum(num_seqs[mate == "2"]),
            
            bases_R1 = sum(sum_len[mate == "1"]),
            bases_R2 = sum(sum_len[mate == "2"]),
            
            read_pairs = reads_R1,
            total_reads = reads_R1 + reads_R2,
            
            sequencing_Gb_R1 = bases_R1 / 1e9,
            sequencing_Gb_R2 = bases_R2 / 1e9,
            sequencing_Gb_total = (bases_R1 + bases_R2) / 1e9,
            
            mean_read_length_R1 = bases_R1 / reads_R1,
            mean_read_length_R2 = bases_R2 / reads_R2,
            
            ratio_R2_R1 = bases_R2 / bases_R1,
            .groups = "drop")

# Check the number of samples
dim(pair_QC)

# Verify paired read counts
sum(pair_QC$reads_R1 != pair_QC$reads_R2)

# Compare R1 and R2 sequencing bases
summary(pair_QC$ratio_R2_R1)

# Compare read lengths
summary(pair_QC$mean_read_length_R1)
summary(pair_QC$mean_read_length_R2)

# Compare sequencing yields
summary(pair_QC$sequencing_Gb_R1)
summary(pair_QC$sequencing_Gb_total)


#
sample_sequencing_depth <- fastq_stats %>%
  mutate(Study=cohort) %>%
  group_by(Study, sample2) %>%
  summarise(n_R1 = sum(mate == "1"),
            n_R2 = sum(mate == "2"),
            total_reads = sum(num_seqs),
            total_bases = sum(sum_len),
            sequencing_Gb = total_bases / 1e9,
            .groups = "drop")

# Verify complete R1/R2 pairs
stopifnot(all(sample_sequencing_depth$n_R1 == 1 &
                sample_sequencing_depth$n_R2 == 1))


sample_sequencing_depth$Study <- ifelse(sample_sequencing_depth$Study=="TaftDH_2018",
                                        "DianaHT_2018",sample_sequencing_depth$Study)

age_levels <- c("0", "0.5", "1", "6", "12", "24", "36")

### Check sample overlap
data.frame(meta_samples = n_distinct(meta_final$sample2),
           depth_samples = n_distinct(depth_test$sample2),
           fig2_samples = n_distinct(coverage_meta$sample2),
           fig2_not_in_meta = length(setdiff(coverage_meta$sample2, meta_final$sample2)),
           meta_not_in_fig2 = length(setdiff(meta_final$sample2, coverage_meta$sample2)),
           fig2_with_depth = sum(unique(coverage_meta$sample2) %in%
                                   sample_sequencing_depth$sample2))


# Merge data
meta_final <- meta_final %>%
  left_join(sample_sequencing_depth, by = c("sample2","Study"))
str(meta_final)


##### Supplementary Fig. S5a: Study composition across age categories ####
meta_final #
colnames(meta_final)

### Count samples from each study in each age category
study_age_count <- meta_final %>%
  subset(sample2 %in% unique(all_samples.genome_info$sample2)) %>%
  subset(!is.na(Time_new2)) %>%
  mutate(Age_group=Time_new2)%>%
  group_by(Study, Age_group) %>%
  summarise(n_samples = n_distinct(sample2),
            .groups = "drop") %>%
  complete(Study,Age_group,fill = list(n_samples = 0))

# Check the total number of samples
sum(study_age_count$n_samples) # Expected: 5822
length(unique(study_age_count$Study)) # Check the number of studies


### Study contribution within each age category
study_age_prop <- study_age_count %>%
  group_by(Age_group) %>%
  mutate(total_age_samples = sum(n_samples),
         proportion = n_samples / total_age_samples,
         percentage = proportion * 100) %>%
  ungroup()

study_age_prop

# Check that contributions sum to 100%
study_age_prop %>%
  group_by(Age_group) %>%
  summarise(total_samples = sum(n_samples),
            total_percentage = sum(percentage),
            n_studies = sum(n_samples > 0),
            .groups = "drop")

### Plot study composition by age category
study_colors <- c("AsnicarF_2017"             = "#E64B35",
                  "BackhedF_2015"             = "#4DBBD5",
                  "Baumann-DudenhoefferAM_2018" = "#8E44AD",
                  "BrooksB_2017"              = "#E69F00",
                  "CasaburiG_2019"            = "#7D6608",
                  "ChuDM_2017"                = "#34495E",
                  "DianaHT_2018"              = "#27AE60",
                  "FerrettiP_2018"            = "#C0392B",
                  "GasparriniAJ_2019"         = "#00A087",
                  "GibsonMK_2016"             = "#1F77B4",
                  "GuglielmoMDD_2019"         = "#C49A6C",
                  "MilaniC_2015"              = "#17BECF",
                  "MurphyR_2019"              = "#2E86C1",
                  "OhS_2017"                  = "#D45087",
                  "OlmMR_2017"                = "#6F42C1",
                  "ParnanenK_2018"            = "#00A6FB",
                  "RahmanSF_2018"             = "#7386D5",
                  "RavehSadkaT_2015"          = "#33a02c",
                  "RoseG_2017"                = "#AF3B8E",
                  "ShaoY_2019"                = "#B8E186",
                  "TapiainenT_2019"           = "#e31a1c",
                  "VatanenT_2016"             = "#FF5C8A",
                  "WampachL_2018"             = "#F19D38",
                  "YassourM_2018"             = "#415D43")


study_age_prop$Age_group <- factor(study_age_prop$Age_group,
                                   levels = c("0","0.5","1","6","12","24","36"))
p_study_age_prop <- ggplot(
  study_age_prop,aes(x = Age_group,y = proportion,fill = Study)) +
  geom_col(width = 0.75,color = "white",linewidth = 0.15) +
  scale_fill_manual(values = study_colors) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1)) +
  labs( x = "Age (months)",
        y = "Proportion of samples",
        fill = "Study") +
  guides(fill = guide_legend(ncol = 1)) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(),
        legend.position = "right",
        legend.text = element_text(size = 8),
        legend.title = element_text(size = 10),
        legend.key.height = grid::unit(0.45, "cm"))
p_study_age_prop
# Save as 7.5 * 5






##### Supplementary Table S3: Mean ± SD of sequencing depth across age categories ####
depth_age_summary <- meta_final %>%
  subset(sample2 %in% unique(all_samples.genome_info$sample2)) %>%
  subset(!is.na(Time_new2)) %>%
  group_by(Time_new2) %>%
  summarise(n_samples = n(),
            mean_depth_Gb = mean(sequencing_Gb, na.rm = TRUE),
            sd_depth_Gb = sd(sequencing_Gb, na.rm = TRUE),
            median_depth_Gb = median(sequencing_Gb, na.rm = TRUE),
            .groups = "drop")

print(depth_age_summary, n = Inf)

# Check the total number of samples
sum(depth_age_summary$n_samples) # Expected: 5822

write_xlsx(depth_age_summary,"depth_age_summary.xlsx")




##### Supplementary Fig. S5b: SNV rate ~ age, study and sequencing depth ####

### Prepare model data
model_data <- meta_final %>%
  select(sample2, Study, Time_new2, SNV_rate_mean, pi_sample, sequencing_Gb) %>%
  distinct() %>%
  mutate(Age_group = factor(as.character(Time_new2), levels = age_levels),
         Study = factor(Study)) %>%
  filter(!is.na(Age_group),
         is.finite(sequencing_Gb), sequencing_Gb > 0,
         is.finite(SNV_rate_mean), SNV_rate_mean >= 0#,
         #is.finite(pi_sample), pi_sample >= 0
  ) %>%
  mutate(log_depth = log10(sequencing_Gb),
         SNV_y = log1p(SNV_rate_mean * 1e6),
         Pi_y = log1p(pi_sample * 1e6))

# Check sample distribution
nrow(model_data)
table(model_data$Age_group)
table(model_data$Study, model_data$Age_group)



#### SNV rate
### Step 1: Fit three models
library(dplyr)
library(ggplot2)
library(emmeans)

age_levels <- c("0", "0.5", "1", "6", "12", "24", "36")

model_data$Age_group <- factor(as.character(model_data$Age_group),levels = age_levels)

# M1: Age only
snv_m1 <- lm(SNV_y ~ Age_group, data = model_data)

# M2: Age + Study
snv_m2 <- lm(SNV_y ~ Age_group + Study, data = model_data)

# M3: Age + Study + sequencing depth
snv_m3 <- lm(SNV_y ~ Age_group + Study + log_depth, data = model_data)

# View results
summary(snv_m1)
summary(snv_m2)
summary(snv_m3)


### Step 2. Calculate adjusted R² for the three models
snv_model_R2 <- data.frame(
  Model = c("M1: Age",
            "M2: Age + Study",
            "M3: Age + Study + Depth"),
  Adj_R2 = c(summary(snv_m1)$adj.r.squared,
             summary(snv_m2)$adj.r.squared,
             summary(snv_m3)$adj.r.squared))

print(snv_model_R2)


### Step 3. Calculate estimated marginal means for each age category in the three models
snv_pred1 <- as.data.frame(emmeans(snv_m1, ~ Age_group)) %>%
  mutate(Model = "M1: Age")

snv_pred2 <- as.data.frame(emmeans(snv_m2, ~ Age_group)) %>%
  mutate(Model = "M2: Age + Study")

snv_pred3 <- as.data.frame(emmeans(snv_m3, ~ Age_group)) %>%
  mutate(Model = "M3: Age + Study + Depth")

snv_pred_all <- bind_rows(snv_pred1,
                          snv_pred2,
                          snv_pred3)

# View results
print(as_tibble(snv_pred_all), n = Inf, width = Inf)


### Step 4. Specify age contrasts and calculate BH-adjusted P values
age_contrasts <- list("0 vs 0.5" = c(1,-1, 0, 0, 0, 0, 0),
                      #"0 vs 1"   = c(1, 0,-1, 0, 0, 0, 0),
                      "0.5 vs 1" = c(0, 1,-1, 0, 0, 0, 0),
                      "1 vs 6"   = c(0, 0, 1,-1, 0, 0, 0),
                      "6 vs 12"  = c(0, 0, 0, 1,-1, 0, 0),
                      "12 vs 24" = c(0, 0, 0, 0, 1,-1, 0),
                      "24 vs 36" = c(0, 0, 0, 0, 0, 1,-1))

# M1
snv_stat1 <- as.data.frame(summary(
  contrast(emmeans(snv_m1, ~ Age_group), age_contrasts),
  adjust = "BH")) %>%
  mutate(Model = "M1: Age")

# M2
snv_stat2 <- as.data.frame(summary(
  contrast(emmeans(snv_m2, ~ Age_group), age_contrasts),
  adjust = "BH")) %>%
  mutate(Model = "M2: Age + Study")

# M3
snv_stat3 <- as.data.frame(summary(
  contrast(emmeans(snv_m3, ~ Age_group), age_contrasts),
  adjust = "BH")) %>%
  mutate(Model = "M3: Age + Study + Depth")

snv_pairwise <- bind_rows(snv_stat1,
                          snv_stat2,
                          snv_stat3)

# View comparison results for each model
snv_pairwise %>%
  select(Model, contrast, estimate, SE, t.ratio, p.value) %>%
  as_tibble() %>%
  print(n = Inf, width = Inf)


### Step 5. Prepare P-value labels with alternating upper and lower positions
# 1. Six comparisons to display
pair_info <- data.frame(contrast = c("0 vs 0.5", "0.5 vs 1", "1 vs 6",
                                     "6 vs 12", "12 vs 24", "24 vs 36"),
                        group1 = c("0", "0.5", "1", "6", "12", "24"),
                        group2 = c("0.5", "1", "6", "12", "24", "36"),
                        pair_id = 1:6)

# 2. Set P-value positions
y_top <- max(snv_pred_all$upper.CL, na.rm = TRUE)
y_min <- min(snv_pred_all$lower.CL, na.rm = TRUE)
y_range <- y_top - y_min

snv_stat_plot <- snv_pairwise %>%
  inner_join(pair_info, by = "contrast") %>%
  mutate(model_id = case_when(
    Model == "M1: Age" ~ 1,
    Model == "M2: Age + Study" ~ 2,
    Model == "M3: Age + Study + Depth" ~ 3),
    
    # Position labels midway between the two age categories
    x_num = (match(group1, age_levels) +
               match(group2, age_levels)) / 2,
    
    # Alternate upper and lower positions for adjacent comparisons
    y_base = y_top + ifelse(pair_id %% 2 == 1,
                            0.15 * y_range,
                            0.40 * y_range),
    
    # Stack labels for the three models within each comparison
    y = y_base + (3-model_id) * 0.055 * y_range-0.15*y_range,
    
    model_short = paste0("M", model_id),
    
    label = ifelse(p.value < 0.001,
                   paste0(model_short, ": P < 0.001"),
                   paste0(model_short, ": P = ", sprintf("%.3f", p.value))))

# View final label positions
snv_stat_plot %>%
  select(Model, contrast, p.value, x_num, y, label) %>%
  as_tibble() %>%
  print(n = Inf, width = Inf)


### Step 6. Set model colors and the figure legend (including adjusted R²)
# Match the nucleotide diversity plot
model_colors <- c("M1: Age" = "#1B9E77",
                  "M2: Age + Study" = "#D95F02",
                  "M3: Age + Study + Depth" = "#7570B3")

# Automatically add adjusted R² to the legend
model_labels <- setNames(paste0(snv_model_R2$Model,
                                "  (Adjusted R² = ",sprintf("%.3f", snv_model_R2$Adj_R2),")"),snv_model_R2$Model)
print(model_labels)


### Step 7. Generate the final plot
p_snv_FDR <- ggplot(snv_pred_all,
                    aes(x = Age_group,y = emmean,color = Model,group = Model)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.2) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                width = 0.12,linewidth = 0.5) +
  
  # P values: alternate upper/lower positions
  geom_text(data = snv_stat_plot,
            aes(x = x_num,y = y,label = label,color = Model),
            inherit.aes = FALSE,show.legend = FALSE,size = 2.8) +
  
  # Model colors and adjusted R²
  scale_color_manual(name = "Model",values = model_colors,
                     breaks = names(model_labels),labels = model_labels) +
  
  # Reserve space for legend and P values
  coord_cartesian(ylim = c(y_min - 0.05 * y_range,
                           y_top + 0.85 * y_range)) +
  
  labs(x = "Age category (months)",
       y = "Estimated log1p(SNV rate × 10^6)",
       caption = "P values are BH-adjusted across six predefined contrasts within each model.") +
  
  theme_classic(base_size = 11) +
  theme(
    # Legend inside upper-left corner
    legend.position = "inside",
    legend.position.inside = c(0.02, 0.93),
    legend.justification = c(0, 1),
    
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    legend.background = element_rect(fill = "white",color = NA),
    
    plot.caption = element_text(size = 8,hjust = 0))

p_snv_FDR
# Save as 7.5 * 5

### Step 8. Perform model comparison and significance tests
# 1. Does sequencing depth improve the model after adjustment for study?
anova(snv_m1, snv_m2)
anova(snv_m2, snv_m3)
anova(snv_m1, snv_m3)

# 2. Effect of sequencing depth
summary(snv_m3)$coefficients["log_depth", , drop = FALSE]

# 3. Does age remain significant after adjustment for study and sequencing depth?
anova(update(snv_m3, . ~ . - Age_group),snv_m3)




##### Supplementary Fig. S5c: Nucleotide diversity ~ age, study and sequencing depth ####

#### Nucleotide diversity
###  Prepare model data
model_data <- meta_final %>%
  select(sample2, Study, Time_new2, SNV_rate_mean, pi_sample, sequencing_Gb) %>%
  distinct() %>%
  mutate(Age_group = factor(as.character(Time_new2), levels = age_levels),
         Study = factor(Study)) %>%
  filter(!is.na(Age_group),
         is.finite(sequencing_Gb), sequencing_Gb > 0,
         #is.finite(SNV_rate_mean), SNV_rate_mean >= 0,
         is.finite(pi_sample), pi_sample >= 0) %>%
  mutate(log_depth = log10(sequencing_Gb),
         SNV_y = log1p(SNV_rate_mean * 1e6),
         Pi_y = log1p(pi_sample * 1e6))

# Check sample distribution
nrow(model_data)
table(model_data$Age_group)
table(model_data$Study, model_data$Age_group)



### Step 1: Fit three models
library(dplyr)
library(ggplot2)
library(emmeans)

age_levels <- c("0", "0.5", "1", "6", "12", "24", "36")

model_data$Age_group <- factor(as.character(model_data$Age_group),levels = age_levels)

# M1: Age only
pi_m1 <- lm(Pi_y ~ Age_group, data = model_data)

# M2: Age + Study
pi_m2 <- lm(Pi_y ~ Age_group + Study, data = model_data)

# M3: Age + Study + sequencing depth
pi_m3 <- lm(Pi_y ~ Age_group + Study + log_depth, data = model_data)

# View results
summary(pi_m1)
summary(pi_m2)
summary(pi_m3)


### Step 2. Calculate adjusted R² for the three models
pi_model_R2 <- data.frame(
  Model = c("M1: Age",
            "M2: Age + Study",
            "M3: Age + Study + Depth"),
  Adj_R2 = c(summary(pi_m1)$adj.r.squared,
             summary(pi_m2)$adj.r.squared,
             summary(pi_m3)$adj.r.squared))

print(pi_model_R2)


### Step 3. Calculate estimated marginal means for each age category in the three models
pi_pred1 <- as.data.frame(emmeans(pi_m1, ~ Age_group)) %>%
  mutate(Model = "M1: Age")

pi_pred2 <- as.data.frame(emmeans(pi_m2, ~ Age_group)) %>%
  mutate(Model = "M2: Age + Study")

pi_pred3 <- as.data.frame(emmeans(pi_m3, ~ Age_group)) %>%
  mutate(Model = "M3: Age + Study + Depth")

pi_pred_all <- bind_rows(pi_pred1,
                         pi_pred2,
                         pi_pred3)

# View results
print(as_tibble(pi_pred_all), n = Inf, width = Inf)


### Step 4. Specify age contrasts and calculate BH-adjusted P values
age_contrasts <- list("0 vs 0.5" = c(1,-1, 0, 0, 0, 0, 0),
                      "0.5 vs 1" = c(0, 1,-1, 0, 0, 0, 0),
                      "1 vs 6"   = c(0, 0, 1,-1, 0, 0, 0),
                      "6 vs 12"  = c(0, 0, 0, 1,-1, 0, 0),
                      "12 vs 24" = c(0, 0, 0, 0, 1,-1, 0),
                      "24 vs 36" = c(0, 0, 0, 0, 0, 1,-1))

# M1
pi_stat1 <- as.data.frame(summary(
  contrast(emmeans(pi_m1, ~ Age_group), age_contrasts),
  adjust = "BH")) %>%
  mutate(Model = "M1: Age")

# M2
pi_stat2 <- as.data.frame(summary(
  contrast(emmeans(pi_m2, ~ Age_group), age_contrasts),
  adjust = "BH")) %>%
  mutate(Model = "M2: Age + Study")

# M3
pi_stat3 <- as.data.frame(summary(contrast(emmeans(pi_m3, ~ Age_group), age_contrasts),
                                  adjust = "BH")) %>%
  mutate(Model = "M3: Age + Study + Depth")

pi_pairwise <- bind_rows(pi_stat1,
                         pi_stat2,
                         pi_stat3)

# View comparison results for each model
pi_pairwise %>%
  select(Model, contrast, estimate, SE, t.ratio, p.value) %>%
  as_tibble() %>%
  print(n = Inf, width = Inf)

### Step 5. Prepare P-value labels with alternating upper and lower positions
# 1. Six comparisons to display
pair_info <- data.frame(contrast = c("0 vs 0.5", "0.5 vs 1", "1 vs 6",
                                     "6 vs 12", "12 vs 24", "24 vs 36"),
                        group1 = c("0", "0.5", "1", "6", "12", "24"),
                        group2 = c("0.5", "1", "6", "12", "24", "36"),
                        pair_id = 1:6)

# 2. Set P-value positions
y_top <- max(pi_pred_all$upper.CL, na.rm = TRUE)
y_min <- min(pi_pred_all$lower.CL, na.rm = TRUE)
y_range <- y_top - y_min

pi_stat_plot <- pi_pairwise %>%
  inner_join(pair_info, by = "contrast") %>%
  mutate(model_id = case_when(
    Model == "M1: Age" ~ 1,
    Model == "M2: Age + Study" ~ 2,
    Model == "M3: Age + Study + Depth" ~ 3),
    
    # Position labels midway between the two age categories
    x_num = (match(group1, age_levels) +
               match(group2, age_levels)) / 2,
    
    # Alternate upper and lower positions for adjacent comparisons
    y_base = y_top + ifelse(pair_id %% 2 == 1,
                            0.15 * y_range,
                            0.40 * y_range),
    
    # Stack labels for the three models within each comparison
    y = y_base + (3-model_id) * 0.055 * y_range-0.15*y_range,
    
    model_short = paste0("M", model_id),
    
    label = ifelse(p.value < 0.001,
                   paste0(model_short, ": P < 0.001"),
                   paste0(model_short, ": P = ", sprintf("%.3f", p.value))))

# View final label positions
pi_stat_plot %>%
  select(Model, contrast, p.value, x_num, y, label) %>%
  as_tibble() %>%
  print(n = Inf, width = Inf)


### Step 6. Set model colors and the figure legend (including adjusted R²)
# Match the original plot
model_colors <- c("M1: Age" = "#1B9E77",
                  "M2: Age + Study" = "#D95F02",
                  "M3: Age + Study + Depth" = "#7570B3")

# Automatically add adjusted R² to the legend
model_labels <- setNames(paste0(pi_model_R2$Model,
                                "  (Adjusted R² = ",sprintf("%.3f", pi_model_R2$Adj_R2),")"),pi_model_R2$Model)
print(model_labels)

### Step 7. Generate the final plot
p_pi_FDR <- ggplot(pi_pred_all,
                   aes(x = Age_group,y = emmean,color = Model,group = Model)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.2) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                width = 0.12,linewidth = 0.5) +
  
  # P values: alternate upper/lower positions
  geom_text(data = pi_stat_plot,
            aes(x = x_num,y = y,label = label,color = Model ),
            inherit.aes = FALSE,show.legend = FALSE,size = 2.8) +
  
  # Model colors and adjusted R²
  scale_color_manual(name = "Model",values = model_colors,
                     breaks = names(model_labels),labels = model_labels) +
  
  # Reserve space for legend and P values
  coord_cartesian(ylim = c(y_min - 0.05 * y_range,
                           y_top + 0.85 * y_range)) +
  
  labs(x = "Age category (months)",
       y = "Estimated log1p(nucleotide diversity × 10^6)",
       caption = "P values are BH-adjusted across six predefined contrasts within each model.") +
  
  theme_classic(base_size = 11) +
  theme(
    # Legend inside upper-left corner
    legend.position = "inside",
    legend.position.inside = c(0.02, 0.93),
    legend.justification = c(0, 1),
    
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 9),
    legend.background = element_rect(
      fill = "white",
      color = NA),
    
    plot.caption = element_text(size = 8,
                                hjust = 0))

p_pi_FDR
# Save as 7.5 * 5


### Step 8. Perform model comparison and significance tests
# 1. Does sequencing depth improve the model after adjustment for study?
anova(pi_m1, pi_m2)
anova(pi_m2, pi_m3)
anova(pi_m1, pi_m3)

# 2. Effect of sequencing depth
summary(pi_m3)$coefficients["log_depth", , drop = FALSE]

# 3. Does age remain significant after adjustment for study and sequencing depth?
anova(update(pi_m3, . ~ . - Age_group),pi_m3)



##### Supplementary Fig. S5d: Genome coverage across age categories ####

## Step 1. Calculate genome coverage for each sample
library(dplyr)
library(ggplot2)
library(writexl)

# Original Fig. 2 genome-level data
snv_sample2 #
colnames(snv_sample2)

# Calculate genome coverage for each sample
sample_coverage <- snv_sample2 %>%
  group_by(sample2) %>%
  summarise(n_genomes = n(),
            mean_genome_coverage = mean(coverage, na.rm = TRUE),
            median_genome_coverage = median(coverage, na.rm = TRUE),
            sd_genome_coverage = sd(coverage, na.rm = TRUE),
            mean_breadth_minCov = mean(breadth_minCov, na.rm = TRUE),
            SNV_rate_mean_check = mean(SNV_rate),
            .groups = "drop")

sample_coverage
summary(sample_coverage$mean_genome_coverage)
summary(sample_coverage$median_genome_coverage)


### Step 2. Merge with age categories used in Fig. 2

# Define the original Fig. 2 age categories
age_levels <- c("0", "0.5", "1", "6", "12", "24", "36")

coverage_meta <- meta_final %>%
  mutate(Age_group = factor(as.character(Time_new2),
                            levels = age_levels)) %>%
  dplyr::select(sample2,
                Study,
                DOL,
                Age_group,
                SNV_rate_mean,
                pi_sample) %>%
  distinct(sample2, .keep_all = TRUE) %>%
  left_join(sample_coverage, by = "sample2") %>%
  filter(!is.na(Age_group),
         is.finite(SNV_rate_mean))

coverage_meta
table(coverage_meta$Age_group)

# Verify the recalculated SNV rate
summary(coverage_meta$SNV_rate_mean -coverage_meta$SNV_rate_mean_check)
# All differences are zero

### Step 3. Summarize genome coverage within each age category

# Mean and SD of genome coverage across seven age categories

coverage_age_summary <- coverage_meta %>%
  group_by(Age_group) %>%
  summarise(n_samples = n(),
            mean_coverage = mean(mean_genome_coverage, na.rm = TRUE),
            sd_coverage = sd(mean_genome_coverage, na.rm = TRUE),
            median_coverage = median(median_genome_coverage, na.rm = TRUE),
            mean_n_genomes = mean(n_genomes, na.rm = TRUE),
            mean_breadth = mean(mean_breadth_minCov, na.rm = TRUE),
            .groups = "drop")
coverage_age_summary

### Step 4. Plot age-associated changes in genome coverage

### Define comparisons
my_com <- list(c("0", "0.5"), c("0.5", "1"),c("1", "6"),c("6", "12"),c("12", "24"),c("24", "36"))

my_col <- c("0"   = "#8c510a","0.5" = "#bf812d","1"   = "#dfc27d","6"   = "#c7eae5",
            "12"  = "#80cdc1","24"  = "#35978f","36"  = "#01665e")

# Prepare plotting data
coverage_plot <- coverage_meta %>%
  filter(!is.na(Age_group),
         is.finite(mean_genome_coverage),
         mean_genome_coverage > 0)

### Wilcoxon tests for adjacent age categories
stat_cov <- bind_rows(lapply(my_com, function(pair) {
  
  x <- coverage_plot$mean_genome_coverage[
    coverage_plot$Age_group == pair[1]
  ]
  
  y <- coverage_plot$mean_genome_coverage[
    coverage_plot$Age_group == pair[2]
  ]
  
  data.frame(
    group1 = pair[1],
    group2 = pair[2],
    p = wilcox.test(x, y, exact = FALSE)$p.value
  )
}))

### FDR correction across six comparisons
stat_cov <- stat_cov %>%
  mutate(p.adj = p.adjust(p, method = "BH"),
         
         x_start = match(group1, levels(coverage_plot$Age_group)),
         x_end = match(group2, levels(coverage_plot$Age_group)),
         
         y.position = max(coverage_plot$mean_genome_coverage) *
           10^(0.08 * row_number()-0.5),
         
         y_tip = y.position / 1.1,
         y_text = y.position * 1.15,
         
         label = paste0("P = ", signif(p.adj, 3)))

### Check adjusted P values
print(stat_cov)

### Plot
p_genome_mean_coverage_age <- ggplot(coverage_plot,
                                     aes(x = Age_group, y = mean_genome_coverage)) +
  geom_jitter(aes(color = Age_group),width = 0.18,alpha = 0.35,size = 0.8) +
  geom_boxplot(width = 0.55,alpha = 0.15,outlier.shape = NA ) +
  
  # Horizontal significance brackets
  geom_segment(data = stat_cov,
               aes(x = x_start, xend = x_end,
                   y = y.position, yend = y.position),inherit.aes = FALSE) +
  
  # Left bracket tips
  geom_segment(data = stat_cov,
               aes(x = x_start, xend = x_start,
                   y = y_tip, yend = y.position),inherit.aes = FALSE) +
  
  # Right bracket tips
  geom_segment(data = stat_cov,
               aes(x = x_end, xend = x_end,
                   y = y_tip, yend = y.position),inherit.aes = FALSE) +
  
  # FDR-adjusted P-value labels
  geom_text(data = stat_cov,
            aes(x = (x_start + x_end) / 2,y = y_text,label = label),
            inherit.aes = FALSE,size = 2.5) +
  
  scale_y_log10() +
  scale_color_manual(values = my_col) +
  
  labs(x = "Age category (months)",
       y = "Mean genome coverage (log10)") +
  
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(),
        legend.position = "none")
p_genome_mean_coverage_age
# Save as 3 * 4




##### Supplementary Fig. S5e-f: Coverage-threshold sensitivity analyses of microbial SNV rate and nucleotide diversity across seven age categories ####

### Step 1. Filter genomes using different coverage thresholds and recalculate SNV metrics
library(dplyr)
library(ggplot2)
library(tidyr)
library(patchwork)

# Original genome-level data with age information
genome_coverage_meta #
coverage_meta #

range(genome_coverage_meta$breadth_minCov)
# Retain genomes meeting different coverage thresholds
coverage_filtered <- bind_rows(
  
  genome_coverage_meta %>%
    filter(coverage >= 10#,breadth_minCov >= 0.5
    ) %>%
    mutate(Coverage_filter = "10x"),
  
  genome_coverage_meta %>%
    filter(coverage >= 20#,breadth_minCov >= 0.5
    ) %>%
    mutate(Coverage_filter = "20x"),
  
  genome_coverage_meta %>%
    filter(coverage >= 50#,breadth_minCov >= 0.5
    ) %>%
    mutate(Coverage_filter = "50x"))

# Recalculate sample-level SNV rate and nucleotide diversity
coverage_snv_sample <- coverage_filtered %>%
  group_by(sample2, Age_group, Coverage_filter) %>%
  summarise(n_genomes = n(),
            SNV_rate_mean = mean(SNV_rate,na.rm = TRUE),
            pi_sample = weighted.mean( nucl_diversity,
                                       w = length * breadth_minCov * log10(coverage + 1),
                                       na.rm = TRUE),
            .groups = "drop")

coverage_snv_sample


### Step 2. Check the number of retained samples in each age category
coverage_retain_summary <- coverage_snv_sample %>%
  group_by(Coverage_filter, Age_group) %>%
  summarise(n_samples = n(),
            n_SNV = sum(is.finite(SNV_rate_mean)),
            n_pi = sum(is.finite(pi_sample)),
            mean_n_genomes = mean(n_genomes),
            mean_n_genomes = mean(n_genomes),
            .groups = "drop")
coverage_retain_summary


### Step 3. Compare the original trajectories in Fig. 2 with those obtained after coverage filtering

# Original Fig. 2 values
original_snv <- coverage_meta %>%
  dplyr::select(sample2,
                Age_group,
                SNV_rate_mean,
                pi_sample) %>%
  mutate(Coverage_filter = "Original")

# Combine original and sensitivity analysis results
snv_sensitivity_all <- bind_rows(
  original_snv,
  coverage_snv_sample %>%
    dplyr::select(sample2,
                  Age_group,
                  SNV_rate_mean,
                  pi_sample,
                  Coverage_filter)) %>%
  mutate(Coverage_filter = factor(Coverage_filter,
                                  levels = c("Original", "10x", "20x", "50x")))

# Summarize mean age-associated trajectories
snv_sensitivity_summary <- snv_sensitivity_all %>%
  group_by(Age_group, Coverage_filter) %>%
  summarise(n_SNV = sum(is.finite(SNV_rate_mean)),
            n_pi = sum(is.finite(pi_sample)),
            mean_SNV = mean(SNV_rate_mean, na.rm = TRUE),
            mean_pi = mean(pi_sample, na.rm = TRUE),
            .groups = "drop" )
snv_sensitivity_summary


### Supplementary Fig. S5e: Coverage-threshold sensitivity analysis of microbial SNV rate
# Plot SNV rate
p_snv_sensitivity <- ggplot(snv_sensitivity_summary,
                            aes(x = Age_group,y = mean_SNV,
                                color = Coverage_filter,group = Coverage_filter)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_y_log10() +
  labs(x = "Age category (months)",
       y = "Mean SNV rate (log10)",
       color = "Coverage filter") +
  theme_bw(base_size = 11)
p_snv_sensitivity

### Supplementary Fig. S5f: Coverage-threshold sensitivity analysis of nucleotide diversity
# Plot nucleotide diversity
p_pi_sensitivity <- ggplot(snv_sensitivity_summary,
                           aes(x = Age_group,y = mean_pi,
                               color = Coverage_filter,group = Coverage_filter)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  scale_y_log10() +
  labs(x = "Age category (months)",
       y = "Mean nucleotide diversity (log10)",
       color = "Coverage filter") +
  theme_bw(base_size = 11) 
p_pi_sensitivity

# Combine
library(patchwork)

# Combine two plots with a shared legend
p_coverage_sensitivity <- (p_snv_sensitivity +p_pi_sensitivity) +
  plot_layout(ncol = 2,guides = "collect") &
  theme(legend.position = "top")

p_coverage_sensitivity




###### Exploration of genome-level and species-level coverage across seven age categories #####


### Step 1. Read metadata and genome information

library(dplyr)
library(tidyr)
library(readr)
library(readxl)
library(writexl)
library(ggplot2)

### 1. Read metadata
meta_df <- read_excel("41467_2022_32805_MOESM3_ESM.xlsx")

### 2. Read genome-level coverage
all_samples.genome_info <- read_tsv(
  "all_samples.genome_info.tsv",
  show_col_types = FALSE
)

### Check
dim(meta_df)
dim(all_samples.genome_info)

colnames(meta_df)
colnames(all_samples.genome_info)

n_distinct(meta_df$Run)
# Expected: 6122

n_distinct(all_samples.genome_info$sample2)
# Expected: 5897


### Step 2. Define seven age categories 

age_levels <- c("0", "0.5", "1", "6", "12", "24", "36")

meta_age <- meta_df %>%
  mutate(
    sample2 = as.character(Run),
    DOL = suppressWarnings(as.numeric(DOL)),
    
    Age_group = case_when(
      DOL >= 0 & DOL <= 1     ~ "0",
      DOL > 1  & DOL <= 14    ~ "0.5",
      DOL > 14 & DOL <= 30    ~ "1",
      DOL > 30 & DOL <= 180   ~ "6",
      DOL > 180 & DOL <= 540  ~ "12",
      DOL > 540 & DOL <= 900  ~ "24",
      DOL > 900               ~ "36"
    ),
    
    Age_group = factor(Age_group, levels = age_levels)
  ) %>%
  select(sample2, Study, DOL, Age_group) %>%
  filter(!is.na(Age_group)) %>%
  distinct(sample2, .keep_all = TRUE)


### Retain successful inStrain samples
fig2_meta <- meta_age %>%
  semi_join(
    all_samples.genome_info %>% distinct(sample2),
    by = "sample2"
  )


### Check
table(fig2_meta$Age_group)

n_distinct(fig2_meta$sample2)
# Expected: 5822

stopifnot(n_distinct(fig2_meta$sample2) == 5822)


### Number of samples in each age category
age_sample_count <- fig2_meta %>%
  count(Age_group, name = "n_total_samples")

print(age_sample_count, n = Inf)



### Step 3. Prepare genome-to-species mapping 

### 3.1 Check taxonomic annotations
genome_species_df <- as_tibble(genome_species_df)

colnames(genome_species_df)
dim(genome_species_df)

stopifnot(all(c("Genome5", "Genome", "Species") %in%
                colnames(genome_species_df)))

### 3.2 Prepare original genome-level coverage data
fig2_genome_coverage <- all_samples.genome_info %>%
  semi_join(fig2_meta, by = "sample2") %>%
  transmute(sample2,
            genome = trimws(as.character(genome)),
            coverage,
            length,
            breadth_minCov) %>%
  left_join(fig2_meta %>%
              select(sample2, Study, Age_group),
            by = "sample2")

### Check
dim(fig2_genome_coverage)
# 3006865 rows

n_distinct(fig2_genome_coverage$sample2)
# 5822

n_distinct(fig2_genome_coverage$genome)
# 33423

### Check for duplicate sample-genome records
stopifnot(!anyDuplicated(
    fig2_genome_coverage[c("sample2", "genome")]))

### 3.3 Build genome-to-species mapping
### Previous analysis confirmed "Genome" as the mapping key
genome_species_map_raw <- genome_species_df %>%
  transmute(genome = trimws(as.character(Genome)),
            Species = trimws(as.character(Species))) %>%
  mutate(Species = na_if(Species, ""),
         Species = na_if(Species, "NA"),
         Species = na_if(Species, "Unclassified")) %>%
  filter(!is.na(genome),
         genome != "") %>%
  distinct()


### 3.4 Check mapping uniqueness
mapping_conflict <- genome_species_map_raw %>%
  group_by(genome) %>%
  summarise(n_species = n_distinct(Species, na.rm = TRUE),
            .groups = "drop") %>%
  filter(n_species > 1)

print(mapping_conflict, n = 20)

stopifnot(nrow(mapping_conflict) == 0)


### 3.5 Remove duplicate annotations
genome_species_map <- genome_species_map_raw %>%
  group_by(genome) %>%
  summarise(Species = first(
      Species[!is.na(Species)],
      default = NA_character_
    ),
    .groups = "drop"
  )


### Check
dim(genome_species_map)

n_distinct(genome_species_map$genome)

n_distinct(genome_species_map$Species, na.rm = TRUE)

print(genome_species_map, n = 20)



### Step 4. Add species annotations
fig2_genome_species <- fig2_genome_coverage %>%
  left_join(genome_species_map,by = "genome")

### 4.1 Mapping completeness
mapping_summary <- fig2_genome_species %>%
  summarise(n_samples = n_distinct(sample2),
            n_records = n(),
            n_genomes = n_distinct(genome),
            n_species = n_distinct(Species, na.rm = TRUE),
            n_annotated = sum(!is.na(Species)),
            pct_annotated =100 * n_annotated / n_records)
print(mapping_summary)

### Expected: 100% annotated, 1124 species
stopifnot(mapping_summary$pct_annotated == 100)


### 4.2 Mapping completeness across age categories
mapping_age_summary <- fig2_genome_species %>%
  group_by(Age_group) %>%
  summarise(n_samples = n_distinct(sample2),
            n_records = n(),
            n_annotated = sum(!is.na(Species)),
            pct_annotated =100 * n_annotated / n_records,
            .groups = "drop")
print(mapping_age_summary, n = Inf)

### Step 5. Genome-level coverage 
### Original inStrain genome-level records
### One row = one sample x one detected genome ID
sample_genome_coverage <- fig2_genome_species %>%
  filter(is.finite(coverage),
         coverage >= 0,
         is.finite(length),
         length > 0) %>%
  transmute(sample2,
            Study,
            Age_group,
            genome,
            Species,
            genome_coverage = coverage,
            length,
            breadth_minCov)

### Check
dim(sample_genome_coverage)
n_distinct(sample_genome_coverage$sample2)
n_distinct(sample_genome_coverage$genome)
print(sample_genome_coverage, n = 20)

### 5.1 Mean genome coverage within each sample
sample_mean_genome_coverage <- sample_genome_coverage %>%
  group_by(sample2, Study, Age_group) %>%
  summarise(n_genomes = n_distinct(genome),
            mean_genome_coverage =mean(genome_coverage),
            median_genome_coverage =median(genome_coverage),
            .groups = "drop" )

### Check
dim(sample_mean_genome_coverage)
# 5822 samples

print(sample_mean_genome_coverage, n = 20)

### 5.2 Overall genome coverage across seven age categories
genome_coverage_age_summary <- sample_mean_genome_coverage %>%
  group_by(Age_group) %>%
  summarise( n_samples = n(),
             mean_coverage =mean(mean_genome_coverage),
             sd_coverage =sd(mean_genome_coverage),
             median_coverage = median(median_genome_coverage),
             mean_n_genomes =mean(n_genomes),
             .groups = "drop")
print(genome_coverage_age_summary, n = Inf)

### 5.3 Coverage of each genome across seven age categories
genome_coverage_age <- sample_genome_coverage %>%
  group_by(genome, Species, Age_group) %>%
  summarise(n_samples = n_distinct(sample2),
            mean_coverage =mean(genome_coverage),
            sd_coverage =sd(genome_coverage),
            median_coverage =median(genome_coverage),
            mean_breadth_minCov =mean(breadth_minCov, na.rm = TRUE),
            .groups = "drop") %>%
  complete(nesting(genome, Species),
           Age_group,
           fill = list(n_samples = 0)) %>%
  left_join(age_sample_count, by = "Age_group") %>%
  mutate(pct_with_record =100 * n_samples / n_total_samples) %>%
  arrange(genome, Age_group)


### Check
dim(genome_coverage_age)

n_distinct(genome_coverage_age$genome)
# 33423

print(genome_coverage_age, n = 20)

### Step 6. Species-level coverage 
### One row = one sample x one species
### Length-weighted coverage across assigned genome records
sample_species_coverage <- sample_genome_coverage %>%
  filter(!is.na(Species)) %>%
  group_by(sample2, Study, Age_group, Species) %>%
  summarise(n_genomes =n_distinct(genome),
            total_length =sum(length),
            species_coverage =sum(genome_coverage * length) / sum(length),
            mean_breadth_minCov =weighted.mean(breadth_minCov,
                                               w = length,
                                               na.rm = TRUE),
            .groups = "drop")


### Check
dim(sample_species_coverage)
# 511655 rows

n_distinct(sample_species_coverage$sample2)
# 5822

n_distinct(sample_species_coverage$Species)
# 1124

print(sample_species_coverage, n = 20)

### 6.1 Mean species coverage within each sample
sample_mean_species_coverage <- sample_species_coverage %>%
  group_by(sample2, Study, Age_group) %>%
  summarise(n_species = n_distinct(Species),
            mean_species_coverage =mean(species_coverage),
            median_species_coverage =median(species_coverage),
            .groups = "drop")

### Check
dim(sample_mean_species_coverage)
# 5822 samples

print(sample_mean_species_coverage, n = 20)

### 6.2 Overall species coverage across seven age categories
species_coverage_age_summary <- sample_mean_species_coverage %>%
  group_by(Age_group) %>%
  summarise(n_samples = n(),
            mean_coverage =mean(mean_species_coverage),
            sd_coverage =sd(mean_species_coverage),
            median_coverage =median(median_species_coverage),
            mean_n_species =mean(n_species),
            .groups = "drop")

print(species_coverage_age_summary, n = Inf)

### 6.3 Coverage of each species across seven age categories
species_coverage_age <- sample_species_coverage %>%
  group_by(Species, Age_group) %>%
  summarise(n_samples = n_distinct(sample2),
            mean_coverage =mean(species_coverage),
            sd_coverage =sd(species_coverage),
            median_coverage =median(species_coverage),
            mean_breadth_minCov =mean(mean_breadth_minCov, na.rm = TRUE),
            .groups = "drop") %>%
  complete(Species,Age_group,fill = list(n_samples = 0)) %>%
  left_join(age_sample_count,by = "Age_group") %>%
  mutate(pct_with_record =
           100 * n_samples / n_total_samples) %>%
  arrange(Species, Age_group)

### Check
dim(species_coverage_age)
# 7868 rows

n_distinct(species_coverage_age$Species)
# 1124

print(species_coverage_age, n = 20)

### Step 7. Compare genome-level and species-level coverage

### 7.1 Genome-level summary
print(genome_coverage_age_summary, n = Inf)

### 7.2 Species-level summary
print(species_coverage_age_summary, n = Inf)

### 7.3 Combined comparison
coverage_age_comparison <- bind_rows(
  genome_coverage_age_summary %>%
    transmute(Level = "Genome",
              Age_group,
              n_samples,
              mean_coverage,
              sd_coverage,
              median_coverage,
              mean_n_records = mean_n_genomes),
  
  species_coverage_age_summary %>%
    transmute(Level = "Species",
              Age_group,
              n_samples,
              mean_coverage,
              sd_coverage,
              median_coverage,
              mean_n_records = mean_n_species))

print(coverage_age_comparison, n = Inf)

### Save files for Supplementary Data 2
write_xlsx(list("Genome_vs_Species" = coverage_age_comparison,
                "Genome_coverage_by_age" = genome_coverage_age,
                "Species_coverage_by_age" = species_coverage_age),
           "Supplementary_Data_Genome_and_Species_Coverage.xlsx")



###### Verified: nucleotide diversity rarefaction analysis ####

############ Read scaffold-level data

#### On the Linux server
cd /mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain/final_result_20260105

head -n 1 all_samples.scaffold_info.tsv | tr '\t' '\n' | nl -ba

# Directly calculate 50x-rarefied nucleotide diversity (π) for each sample
awk -F'\t' '
BEGIN {
    OFS = "\t"
    print "sample2", "eligible_bases_50x", "pi_rarefied_50x", "n_scaffolds_50x"
}

NR == 1 {
    for (i = 1; i <= NF; i++) {
        col[$i] = i
    }
    next
}

{
    sample = $(col["sample2"])
    len = $(col["length"])
    br = $(col["breadth_rarefied"])
    pi = $(col["nucl_diversity_rarefied"])

    if (sample == "" || len == "" || br == "" || pi == "" || pi == "NA") next

    if (len > 0 && br > 0) {
        bases = len * br

        total_bases[sample] += bases
        total_pi[sample] += bases * pi
        n_scaffolds[sample]++
    }
}

END {
    for (sample in total_bases) {
        print sample, total_bases[sample], \
              total_pi[sample] / total_bases[sample], \
              n_scaffolds[sample]
    }
}
' all_samples.scaffold_info.tsv > sample_rarefied_pi50.tsv


# Check
head sample_rarefied_pi50.tsv

wc -l sample_rarefied_pi50.tsv

ls -lh sample_rarefied_pi50.tsv


### In R
### Reviewer 3. 50x rarefaction analyses
### Figure a. Original versus 50x-rarefied nucleotide diversity
### Figure b. Sample retention after rarefaction
### Figure c. Callable-base retention
library(emmeans)

### Step 1. Read sample-level rarefied pi
pi50_sample <- read_tsv("sample_rarefied_pi50.tsv", show_col_types = FALSE)

### Add information on the seven age categories
pi50_sample <- pi50_sample %>%
  inner_join(fig2_meta %>% select(sample2, Study, Age_group), by = "sample2") %>%
  mutate(Age_group = factor(as.character(Age_group),
                            levels = c("0", "0.5", "1", "6", "12", "24", "36")))

### Check
dim(pi50_sample)
table(pi50_sample$Age_group)

summary(pi50_sample$eligible_bases_50x)


############ Figure a. Original versus 50x-rarefied nucleotide diversity

### Step 2. Retain samples with at least 100 kb of eligible bases
pi50_filtered <- pi50_sample %>%
  filter(eligible_bases_50x >= 100000)

### Summarize rarefied pi by age
pi50_age_summary <- pi50_filtered %>%
  group_by(Age_group) %>%
  summarise(n_samples = n(),
            mean_pi50 = mean(pi_rarefied_50x),
            sd_pi50 = sd(pi_rarefied_50x),
            median_pi50 = median(pi_rarefied_50x),
            .groups = "drop")
print(pi50_age_summary, n = Inf)


### Step 3. Compare with the original Fig. 2B
### Original pi from Fig. 2B
pi50_compare <- pi50_filtered %>%
  left_join(meta_final %>%
              select(sample2, pi_sample) %>%
              distinct(sample2, .keep_all = TRUE),
            by = "sample2") %>%
  rename(pi_original = pi_sample)

### Compare original and rarefied pi
pi50_compare_age <- pi50_compare %>%
  group_by(Age_group) %>%
  summarise(n_samples = n(),
            mean_original_pi = mean(pi_original, na.rm = TRUE),
            mean_rarefied_pi = mean(pi_rarefied_50x, na.rm = TRUE),
            .groups = "drop")
print(pi50_compare_age, n = Inf)


### Step 4. Test six adjacent age-category comparisons for Figure a
### Wilcoxon rank-sum tests; BH correction is applied to six comparisons per method
pi50_wilcox_original <- pairwise.wilcox.test(x = pi50_compare$pi_original,
                                             g = pi50_compare$Age_group,
                                             p.adjust.method = "none",
                                             exact = FALSE)

pi50_wilcox_rarefied <- pairwise.wilcox.test(x = pi50_compare$pi_rarefied_50x,
                                             g = pi50_compare$Age_group,
                                             p.adjust.method = "none",
                                             exact = FALSE)

### Extract the six adjacent comparisons (later age category vs earlier age category)
pi50_adjacent <- data.frame(contrast = c("0 vs 0.5", "0.5 vs 1", "1 vs 6",
                                         "6 vs 12", "12 vs 24", "24 vs 36"),
                            x_start = 1:6,x_end = 2:7,
                            x_num = c(1.5, 2.5, 3.5, 4.5, 5.5, 6.5),
                            p_original = c(pi50_wilcox_original$p.value["0.5", "0"],
                                           pi50_wilcox_original$p.value["1", "0.5"],
                                           pi50_wilcox_original$p.value["6", "1"],
                                           pi50_wilcox_original$p.value["12", "6"],
                                           pi50_wilcox_original$p.value["24", "12"],
                                           pi50_wilcox_original$p.value["36", "24"]),
                            p_rarefied = c(pi50_wilcox_rarefied$p.value["0.5", "0"],
                                           pi50_wilcox_rarefied$p.value["1", "0.5"],
                                           pi50_wilcox_rarefied$p.value["6", "1"],
                                           pi50_wilcox_rarefied$p.value["12", "6"],
                                           pi50_wilcox_rarefied$p.value["24", "12"],
                                           pi50_wilcox_rarefied$p.value["36", "24"])) %>%
  mutate(p_original_BH = p.adjust(p_original, method = "BH"),
         p_rarefied_BH = p.adjust(p_rarefied, method = "BH"),
         sig_original = as.character(cut(p_original_BH,
                                         breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                                         labels = c("***", "**", "*", "ns"),
                                         right = FALSE)),
         sig_rarefied = as.character(cut(p_rarefied_BH,
                                         breaks = c(-Inf, 0.001, 0.01, 0.05, Inf),
                                         labels = c("***", "**", "*", "ns"),
                                         right = FALSE)))
print(pi50_adjacent)

### Set the positions of significance labels in Figure a
pi50_y_top <- max(pi50_compare_age$mean_original_pi,
                  pi50_compare_age$mean_rarefied_pi, na.rm = TRUE)
pi50_y_min <- min(pi50_compare_age$mean_original_pi,
                  pi50_compare_age$mean_rarefied_pi, na.rm = TRUE)
pi50_y_range <- pi50_y_top - pi50_y_min

pi50_sig_plot <- pi50_adjacent %>%
  mutate(y_base = pi50_y_top + c(0.18, 0.55, 0.18, 0.55, 0.18, 0.55) * pi50_y_range,
         y_original = y_base + 0.12 * pi50_y_range,
         y_rarefied = y_base + 0.26 * pi50_y_range,
         label_original = paste0("O: ", sig_original),
         label_rarefied = paste0("R: ", sig_rarefied))


### Step 5. Plot Figure a
pi50_plot <- pi50_compare_age %>%
  select(Age_group,mean_original_pi,mean_rarefied_pi) %>%
  pivot_longer(cols = c(mean_original_pi, mean_rarefied_pi),
               names_to = "Method",
               values_to = "Nucleotide_diversity")

p_pi50 <- ggplot(pi50_plot,
                 aes(x = Age_group,y = Nucleotide_diversity,color = Method,group = Method)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 2) +
  geom_segment(data = pi50_sig_plot,
               aes(x = x_start, xend = x_end, y = y_base, yend = y_base),
               inherit.aes = FALSE, color = "grey45", linewidth = 0.35) +
  geom_text(data = pi50_sig_plot,
            aes(x = x_num, y = y_original, label = label_original),
            inherit.aes = FALSE, color = "#009E73", size = 2.7) +
  geom_text(data = pi50_sig_plot,
            aes(x = x_num, y = y_rarefied, label = label_rarefied),
            inherit.aes = FALSE, color = "#CC79A7", size = 2.7) +
  scale_color_manual(values = c("mean_original_pi" = "#009E73",
                                "mean_rarefied_pi" = "#CC79A7"),
                     labels = c("Original pi", "50x-rarefied pi")) +
  coord_cartesian(ylim = c(pi50_y_min - 0.05 * pi50_y_range,
                           pi50_y_top + 0.95 * pi50_y_range)) +
  labs(x = "Age (months)",
       y = "Mean nucleotide diversity",
       color = "Method"#,
       #caption = "Adjacent age-category Wilcoxon rank-sum tests; BH-adjusted within each method (6 comparisons).\nO = original pi; R = 50x-rarefied pi; ns: P >= 0.05; *: P < 0.05; **: P < 0.01; ***: P < 0.001."
  ) +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank()) +
  theme(legend.position = "top",
        plot.caption = element_text(size = 7, hjust = 0))
p_pi50

############ Figure b. Sample retention after rarefaction
### Step 6. Check sample retention after rarefaction
### Number of samples retained at different eligible-base thresholds

pi50_retention <- pi50_sample %>%
  group_by(Age_group) %>%
  summarise(n_samples_with_50x = n(),
            n_samples_10kb = sum(eligible_bases_50x >= 10000),
            n_samples_100kb = sum(eligible_bases_50x >= 100000),
            n_samples_1Mb = sum(eligible_bases_50x >= 1000000),
            median_eligible_bases = median(eligible_bases_50x),
            .groups = "drop") %>%
  left_join(fig2_meta %>%
              count(Age_group, name = "n_original_samples"),
            by = "Age_group") %>%
  mutate(retention_100kb_pct =
           100 * n_samples_100kb / n_original_samples)
print(pi50_retention, n = Inf)

### 6.1 Prepare plotting data
sample_retention_plot <- pi50_retention %>%
  mutate(retained_pct = 100 * n_samples_100kb / n_original_samples,
         
         label = paste0(
           n_samples_100kb, "/", n_original_samples,
           "\n", round(retained_pct, 1), "%"))
print(sample_retention_plot, n = Inf)

### 6.2 Plot
p_sample_retention <- ggplot(sample_retention_plot,
                             aes(x = Age_group, y = retained_pct)) +
  geom_col(fill = "#35978f",width = 0.65,alpha = 0.8) +
  geom_text(aes(label = label),vjust = -0.35, size = 3) +
  scale_y_continuous(limits = c(0, 115),breaks = seq(0, 100, 20)) +
  labs(x = "Age category (months)",
       y = "Samples retained (%)") +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank())
print(p_sample_retention)


############ Figure c. Callable-base retention

### Step 7. Calculate the number of bases callable at >=5x in the original analysis
bases5_sample <- all_samples.genome_info %>%
  semi_join(fig2_meta, by = "sample2") %>%
  filter(is.finite(length),
         is.finite(breadth_minCov),
         length > 0) %>%
  group_by(sample2) %>%
  summarise(callable_bases_5x = sum(length * breadth_minCov),
            .groups = "drop")


### Step 8. Add rarefied bases
bases_retention_all <- fig2_meta %>%
  select(sample2, Age_group) %>%
  left_join(bases5_sample, by = "sample2") %>%
  left_join(pi50_sample %>%
              select(sample2, eligible_bases_50x),
            by = "sample2") %>%
  mutate(eligible_bases_50x = replace_na(eligible_bases_50x, 0)) %>%
  filter(callable_bases_5x > 0) %>%
  mutate(pct_bases_retained =
           100 * eligible_bases_50x / callable_bases_5x)

### Step 9. Quality checks
nrow(bases_retention_all)
summary(bases_retention_all$pct_bases_retained)
sum(bases_retention_all$pct_bases_retained > 100)

### Step 10. Summarize by age
bases_age_summary <- bases_retention_all %>%
  group_by(Age_group) %>%
  summarise(n_samples = n(),
            mean_pct = mean(pct_bases_retained),
            median_pct = median(pct_bases_retained),
            q25 = quantile(pct_bases_retained, 0.25),
            q75 = quantile(pct_bases_retained, 0.75),
            median_bases_5x_Mb =median(callable_bases_5x) / 1e6,
            median_bases_50x_Mb =median(eligible_bases_50x) / 1e6,
            .groups = "drop")

print(bases_age_summary, n = Inf)

# Plot
p_bases_retention <- ggplot(bases_retention_all,
                            aes(x = Age_group,y = pct_bases_retained)) +
  geom_boxplot(fill = "#80cdc1",alpha = 0.5,width = 0.55,outlier.shape = NA) +
  geom_jitter(color = "#35978f",alpha = 0.12,size = 0.5,width = 0.16) +
  geom_text(data = bases_age_summary,
            aes(x = Age_group,y = median_pct + 5,label = paste0(round(median_pct, 1), "%")),
            inherit.aes = FALSE,size = 3) +
  scale_y_continuous(limits = c(0, 105),breaks = seq(0, 100, 20)) +
  labs(x = "Age category (months)",
       y = "Callable bases retained at 50× (%)") +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank())
print(p_bases_retention)

### Combine figures
p_rarefaction_retention <- wrap_plots(p_pi50,
                                      p_sample_retention,
                                      p_bases_retention,
                                      ncol = 3,nrow = 1) +
  plot_annotation(tag_levels = "a")

print(p_rarefaction_retention)
# Save as 4* 10





##### Supplementary Fig. S6a: Distribution of strain heterogeneity across age-annotated metagenome-assembled genomes (MAGs) derived from samples shared between our study and ELGG (32,277 MAGs in total) ####

### Step 1. Read the data
meta_final #
ref_genome_32277 <- read_excel( "41467_2022_32805_MOESM4_ESM.xlsx")
ref_genome_2172 <- read_excel("41467_2022_32805_MOESM5_ESM.xlsx")

dim(meta_final)
colnames(meta_final)
table(meta_final$Time_new2)

dim(ref_genome_32277)
colnames(ref_genome_32277)

dim(ref_genome_2172)
colnames(ref_genome_2172)

summary(ref_genome_32277$`Strain heterogeneity`)
summary(ref_genome_2172$`Strain heterogeneity`)

### Step 2. Prepare age metadata using the existing Time_new2 age categories
age_levels <- c("0", "0.5", "1", "6", "12", "24", "36")

meta_age <- meta_final %>%
  transmute(sample2 = as.character(Run),Study,DOL,
            Age_group = factor(as.character(Time_new2),levels = age_levels)) %>%
  distinct(sample2, .keep_all = TRUE)
dim(meta_age)
table(meta_age$Age_group)
stopifnot(!anyDuplicated(meta_age$sample2))

### Step 3. Map SGB IDs to representative genomes and species names
ref_species <- ref_genome_2172 %>%
  transmute(SGB_ID = as.character(SGBs_ID),Representative_genome = as.character(Genome),
            Species_rep = str_extract(as.character(`Taxonomy lineage (GTDB)`),"s__[^;|]+")) %>%
  mutate(Species_rep = str_remove(Species_rep,"^s__"),
         Species_rep = str_trim(Species_rep),Species_rep = na_if(Species_rep,"")) %>%
  distinct()
dim(ref_species)
n_distinct(ref_species$SGB_ID)
stopifnot(!anyDuplicated(ref_species$SGB_ID))

### Step 4. Prepare MAG IDs, original sample accessions, SGBs and heterogeneity values
mag_info <- ref_genome_32277 %>%
  transmute(MAG = as.character(Genome),
            sample2 = str_extract(as.character(Genome),"(SRR|ERR|DRR)[0-9]+"),
            SGB_ID = as.character(SGBs_ID),H_pct = as.numeric(`Strain heterogeneity`),
            Genome_depth = as.numeric(`Genome depth`),Completeness = as.numeric(Completeness),
            Contamination = as.numeric(Contamination),
            Species_MAG = str_extract(as.character(`Taxonomy lineage (GTDB)`),"s__[^;|]+")) %>%
  mutate(Species_MAG = str_remove(Species_MAG,"^s__"),
         Species_MAG = str_trim(Species_MAG),Species_MAG = na_if(Species_MAG,""))
dim(mag_info)
n_distinct(mag_info$MAG)
stopifnot(!anyDuplicated(mag_info$MAG))

### Step 5. Attach source-sample age and species taxonomy to each MAG
mag_age_all <- mag_info %>%
  left_join(meta_age,by = "sample2") %>%
  left_join(ref_species,by = "SGB_ID") %>%
  mutate(Species = coalesce(Species_rep,Species_MAG),
         Species = if_else(is.na(Species),paste0("Unclassified_",SGB_ID),Species),
         H_low_0.5 = H_pct < 0.5)
dim(mag_age_all)

mag_mapping_check <- mag_age_all %>%
  summarise(n_MAGs = n(),n_unique_MAGs = n_distinct(MAG),
            n_sample_ID_found = sum(!is.na(sample2)),n_age_matched = sum(!is.na(Age_group)),
            n_SGB_available = sum(!is.na(SGB_ID)),
            n_representative_matched = sum(!is.na(Representative_genome)),
            n_H_available = sum(!is.na(H_pct)),pct_age_matched = 100 * n_age_matched / n_MAGs)
print(mag_mapping_check,width = Inf)
stopifnot(nrow(mag_age_all) == nrow(mag_info))

### Step 6. Keep MAGs with valid age, SGB and heterogeneity data
mag_age <- mag_age_all %>%
  filter(!is.na(Age_group),!is.na(SGB_ID),!is.na(H_pct))
dim(mag_age)
table(mag_age$Age_group)
summary(mag_age$H_pct)
table(mag_age$H_low_0.5)
n_distinct(mag_age$sample2)
n_distinct(mag_age$SGB_ID)
n_distinct(mag_age$Species)

### Step 7. Overall MAG-level heterogeneity by age
H_age_summary <- mag_age %>%
  group_by(Age_group) %>%
  summarise(n_MAGs = n(),n_samples = n_distinct(sample2),n_SGBs = n_distinct(SGB_ID),
            mean_H = mean(H_pct),sd_H = sd(H_pct),median_H = median(H_pct),
            Q1_H = quantile(H_pct,0.25),Q3_H = quantile(H_pct,0.75),
            n_H_below_0.5 = sum(H_pct < 0.5),pct_H_below_0.5 = 100 * mean(H_pct < 0.5),
            .groups = "drop")
print(H_age_summary,n = Inf,width = Inf)

### Step 8. Collapse multiple MAGs within the same sample x SGB combination
sample_sgb_H <- mag_age %>%
  group_by(sample2,Study,Age_group,SGB_ID,Species) %>%
  summarise(n_MAGs = n(),median_H = median(H_pct),max_H = max(H_pct),
            all_MAGs_H_below_0.5 = all(H_pct < 0.5),.groups = "drop")
dim(sample_sgb_H)
table(sample_sgb_H$n_MAGs)

sample_sgb_age_summary <- sample_sgb_H %>%
  group_by(Age_group) %>%
  summarise(n_sample_SGB = n(),n_samples = n_distinct(sample2),
            n_low_H = sum(all_MAGs_H_below_0.5),pct_low_H = 100 * mean(all_MAGs_H_below_0.5),
            .groups = "drop")
print(sample_sgb_age_summary,n = Inf)

### Step 9. Heterogeneity for the same SGB/species in each age category
SGB_age_H <- mag_age %>%
  group_by(SGB_ID,Species,Age_group) %>%
  summarise(n_MAGs = n(),n_samples = n_distinct(sample2),median_H = median(H_pct),
            mean_H = mean(H_pct),sd_H = sd(H_pct),Q1_H = quantile(H_pct,0.25),
            Q3_H = quantile(H_pct,0.75),n_H_below_0.5 = sum(H_pct < 0.5),
            pct_H_below_0.5 = 100 * mean(H_pct < 0.5),.groups = "drop") %>%
  arrange(Species,SGB_ID,Age_group)
dim(SGB_age_H)
print(SGB_age_H,n = 30,width = Inf)

### Step 10. List MAG counts, age coverage and H distribution for each SGB/species
species_overview <- mag_age %>%
  group_by(SGB_ID,Species) %>%
  summarise(n_MAGs = n(),n_samples = n_distinct(sample2),
            n_age_groups = n_distinct(Age_group),
            age_coverage = paste(age_levels[age_levels %in% as.character(Age_group)],collapse = ", "),
            median_H = median(H_pct),Q1_H = quantile(H_pct,0.25),
            Q3_H = quantile(H_pct,0.75),pct_H_below_0.5 = 100 * mean(H_pct < 0.5),
            .groups = "drop") %>%
  arrange(desc(n_MAGs))
print(species_overview,n = 30,width = Inf)

table(species_overview$n_age_groups)

### Step 11. Identify SGBs with >=3 MAGs at each age: 0, 0.5 and 1 month
early_species_H <- species_age_H %>%
  filter(as.character(Age_group) %in% c("0","0.5","1"),n_MAGs >= 3) %>%
  group_by(SGB_ID,Species) %>%
  filter(n_distinct(Age_group) == 3) %>%
  ungroup() %>%
  arrange(Species,SGB_ID,Age_group)
dim(early_species_H)
n_distinct(early_species_H$SGB_ID)
print(early_species_H,n = 30,width = Inf)

table(early_species_H$pct_H_below_0.5)


### Step 12. Boxplot of MAG-level heterogeneity by age
p_H_age <- ggplot(mag_age,aes(x = Age_group,y = H_pct)) +
  geom_boxplot(aes(fill = Age_group),outlier.shape = NA,width = 0.6,alpha = 0.75,linewidth = 0.45) +
  geom_jitter(width = 0.16,alpha = 0.20,size = 0.7,color = "grey40") +
  geom_hline(yintercept = 0.5,linetype = "dashed",color = "#D55E00",linewidth = 0.6) +
  annotate("text",x = 3.5,y = 0.5,label = "0.5% threshold",hjust = 0,
           vjust = -0.3,size = 3,color = "#D55E00") +
  scale_fill_manual(values = c("#8c510a", "#bf812d", "#dfc27d",
                               "#c7eae5", "#80cdc1", "#35978f", "#01665e")) +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.02),
                     breaks = c(0, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0)) +
  coord_cartesian(ylim = c(0, 2.0), clip = "off") +
  labs(x = "Age (months)",
       y = "Strain heterogeneity (%)") +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(),
        legend.position = "none",
        axis.text = element_text(size = 10,color = "black"),
        axis.title = element_text(size = 11,color = "black"),
        panel.border = element_rect(color = "black",linewidth = 0.5),
        plot.margin = margin(5.5, 30, 5.5, 5.5))
p_H_age



### Pairwise Wilcoxon tests between adjacent age categories
age_pairs <- list(c("0", "0.5"),c("0.5", "1"),c("1", "6"),
                  c("6", "12"),c("12", "24"),c("24", "36"))

p_values <- sapply(age_pairs, function(pair) {
  x <- mag_age$H_pct[mag_age$Age_group == pair[1]]
  y <- mag_age$H_pct[mag_age$Age_group == pair[2]]
  wilcox.test(x, y, exact = FALSE)$p.value
})

# BH-FDR correction
stat_age <- data.frame(group1 = c("0", "0.5", "1", "6", "12", "24"),
                       group2 = c("0.5", "1", "6", "12", "24", "36"),
                       p_value = p_values) %>%
  mutate(p_BH = p.adjust(p_value, method = "BH"),
         label = case_when(p_BH < 0.001 ~ "***",
                           p_BH < 0.01 ~ "**",
                           p_BH < 0.05 ~ "*",
                           TRUE ~ "ns"),
         p_label = sprintf("%.2e", p_BH),
         x1 = 1:6,
         x2 = 2:7,
         x = (x1 + x2)/2,
         y = rep(c(0.28, 0.38), 3))
print(stat_age)

p_H_age <- p_H_age +
  geom_segment(data = stat_age,
               aes(x = x1, xend = x2, y = y*3.5, yend = y*3.5),
               inherit.aes = FALSE,
               linewidth = 0.4) +
  geom_text(data = stat_age,
            aes(x = x, y = y * 4.5, label = p_label),
            inherit.aes = FALSE,
            size = 3.5)
p_H_age




##### Supplementary Fig. S6b: Proportion of MAGs exhibiting strain heterogeneity below 0.5% across age categories ####

### Step 13. Percentage of MAGs with H <0.5% across age categories
p_H_low_age <- ggplot(H_age_summary,aes(x = Age_group,y = pct_H_below_0.5)) +
  geom_col(aes(fill=Age_group),width = 0.7) +
  geom_text(aes(label = paste0(round(pct_H_below_0.5,1),"%")),vjust = -0.4,size = 3.5) +
  scale_y_continuous(limits = c(0,110)) +
  theme_bw() +
  scale_fill_manual(values = c("#8c510a", "#bf812d", "#dfc27d",
                               "#c7eae5", "#80cdc1", "#35978f", "#01665e")) +
  labs(x = "Age (months)",y = "MAGs with strain heterogeneity <0.5% (%)") +
  theme(panel.grid = element_blank(),
        legend.position = "none")
p_H_low_age





##### Supplementary Fig. S6c: Age-associated distributions of strain heterogeneity in six representative early-life gut bacterial species ####

#### Test
### Analysis of MAG multiplicity within sample–SGB combinations across infant age categories
### Step 1. Create a complete MAG–sample–SGB mapping table ###
library(scales)

age_levels <- c("0", "0.5", "1", "6", "12", "24", "36")

# Use all 32,277 MAGs without filtering by age or H
# mag_age_all was created above
dim(mag_age_all)
MAG_catalog_all <- mag_age_all %>%
  transmute(MAG = as.character(MAG),
            sample2 = as.character(sample2),
            Study,
            Age_group = factor(as.character(Age_group),levels = age_levels),
            SGB_ID = as.character(SGB_ID),
            Representative_genome,
            Species,
            H_pct,
            Genome_depth,
            Completeness,
            Contamination)

# Check for duplicate MAGs
stopifnot(!anyDuplicated(MAG_catalog_all$MAG))


### Step 2. Count MAGs per sample × SGB combination ###
sample_SGB_MAG_count <- MAG_catalog_all %>%
  filter(!is.na(sample2),!is.na(SGB_ID)) %>%
  group_by(sample2,SGB_ID) %>%
  summarise(Study = first(Study),
            Age_group = first(Age_group),
            Representative_genome = first(Representative_genome),
            Species = first(Species),
            
            # Number of MAGs within the same sample and SGB
            n_MAGs = n_distinct(MAG),
            
            # Individual MAG names
            MAG_names = paste(MAG, collapse = "; "),
            
            # H information
            n_H_available = sum(!is.na(H_pct)),
            n_MAGs_H_below_0.5 = sum(H_pct < 0.5, na.rm = TRUE),
            
            median_H = if (all(is.na(H_pct))) {
              NA_real_
            } else {
              median(H_pct, na.rm = TRUE)
            },
            
            max_H = if (all(is.na(H_pct))) {
              NA_real_
            } else {
              max(H_pct, na.rm = TRUE)
            },
            
            .groups = "drop") %>%
  arrange(desc(n_MAGs), SGB_ID, sample2)

meta_final #
dim(meta_final)
test <- meta_final %>% filter(!is.na(SNV_rate_mean),!is.na(pi_sample))
dim(test)
# 5894 samples
length(unique(sample_SGB_MAG_count$sample2))
# 5920 samples

sample_SGB_MAG_count <- sample_SGB_MAG_count %>%
  filter(sample_SGB_MAG_count$sample2%in%test$sample2)
length(unique(sample_SGB_MAG_count$sample2))
# 5711 samples

# View results
print(sample_SGB_MAG_count, n = 30, width = Inf)

# How many MAGs correspond to each sample × SGB combination?
table(sample_SGB_MAG_count$n_MAGs)

# What is the maximum number of MAGs?
max(sample_SGB_MAG_count$n_MAGs)


### Step 3. Identify SGBs with multiple MAGs within the same sample
# Retain only sample × SGB combinations with >=2 MAGs
multi_MAG_sample_SGB <- sample_SGB_MAG_count %>%
  filter(n_MAGs >= 2) %>%
  arrange(desc(n_MAGs), Species, sample2)

# How many such combinations are there?
nrow(multi_MAG_sample_SGB)

# How many samples contain such combinations?
n_distinct(multi_MAG_sample_SGB$sample2)

# How many SGBs are involved?
n_distinct(multi_MAG_sample_SGB$SGB_ID)

# View all combinations
print(multi_MAG_sample_SGB, n = Inf, width = Inf)

# How many MAGs are in each combination?
table(multi_MAG_sample_SGB$n_MAGs)



### Step 4. Retrieve detailed information for each MAG in these combinations
# Complete information for each MAG in each multi-MAG combination
multi_MAG_details <- MAG_catalog_all %>%
  semi_join(multi_MAG_sample_SGB,by = c("sample2", "SGB_ID")) %>%
  left_join(multi_MAG_sample_SGB %>%
              select(sample2, SGB_ID, n_MAGs),by = c("sample2", "SGB_ID")) %>%
  arrange(desc(n_MAGs),
          SGB_ID,
          sample2,
          MAG)

print(multi_MAG_details, n = Inf, width = Inf)

# Check whether the number of MAG rows matches the count for each combination
multi_MAG_details %>%
  count(sample2, SGB_ID, name = "n_MAGs_check") %>%
  left_join(multi_MAG_sample_SGB %>%
              select(sample2, SGB_ID, n_MAGs),
            by = c("sample2", "SGB_ID")) %>%
  summarise(n_inconsistent = sum(n_MAGs_check != n_MAGs)) %>%
  print()

### Step 5. Identify which of the 2,172 SGBs contain multiple MAGs within the same sample
# Based on Step 3, summarize the overall distribution for each SGB.
# Number of MAGs per SGB among all 32,277 MAGs
SGB_total_MAGs <- MAG_catalog_all %>%
  filter(!is.na(SGB_ID)) %>%
  group_by(SGB_ID) %>%
  summarise(n_MAGs_total = n_distinct(MAG),
            .groups = "drop")

# Number of MAGs per SGB across source samples
SGB_sample_summary <- sample_SGB_MAG_count %>%
  group_by(SGB_ID) %>%
  summarise(n_samples = n_distinct(sample2),
            n_sample_SGB = n(),
            n_samples_multi_MAG = sum(n_MAGs >= 2),
            pct_samples_multi_MAG =100 * mean(n_MAGs >= 2),
            max_MAGs_per_sample = max(n_MAGs),
            mean_MAGs_per_sample = mean(n_MAGs),
            .groups = "drop")

# Retain all 2,172 reference catalog entries
SGB_MAG_overview <- ref_species %>%
  left_join(SGB_total_MAGs, by = "SGB_ID") %>%
  left_join(SGB_sample_summary, by = "SGB_ID") %>%
  mutate(across(c(n_MAGs_total,
                  n_samples,
                  n_sample_SGB,
                  n_samples_multi_MAG,
                  max_MAGs_per_sample),
                ~ replace_na(.x, 0L)),
         pct_samples_multi_MAG =replace_na(pct_samples_multi_MAG, 0),
         mean_MAGs_per_sample =replace_na(mean_MAGs_per_sample, 0)) %>%
  arrange(desc(n_samples_multi_MAG),
          desc(max_MAGs_per_sample),
          desc(n_MAGs_total))

print(SGB_MAG_overview, n = 30, width = Inf)

# How many SGBs contain multiple MAGs within the same sample?
SGB_MAG_overview %>%
  summarise(n_SGBs_total = n(),
            n_SGBs_multi_MAG = sum(n_samples_multi_MAG > 0),
            pct_SGBs_multi_MAG =
              100 * mean(n_samples_multi_MAG > 0),
            max_MAGs_per_sample = max(max_MAGs_per_sample)) %>%
  print(width = Inf)


### Visualization 1: Distribution of MAG counts per sample × SGB combination
# Count sample–SGB combinations for each MAG count
MAG_count_distribution <- sample_SGB_MAG_count %>%
  count(n_MAGs, name = "n_sample_SGB") %>%
  mutate( percentage =100 * n_sample_SGB / sum(n_sample_SGB))

print(MAG_count_distribution, n = Inf)

# Display MAG count categories separately, with complete counts retained in the table above
MAG_count_plot <- sample_SGB_MAG_count %>%
  mutate( MAG_category = case_when(n_MAGs == 1 ~ "1",
                                   n_MAGs == 2 ~ "2"),
          MAG_category = factor(MAG_category,levels = c("1", "2"))) %>%
  count(MAG_category, name = "n_pairs") %>%
  complete(MAG_category,fill = list(n_pairs = 0)) %>%
  mutate(percentage = 100 * n_pairs / sum(n_pairs))


p_MAG_distribution <- ggplot(MAG_count_plot,
                             aes(x = MAG_category, y = n_pairs)) +
  geom_col(aes(fill = MAG_category == "1"),
           width = 0.6, color = "black", linewidth = 0.3) +
  geom_text(aes(label = n_pairs),
            vjust = -0.5, size = 3.5) +
  scale_fill_manual(values = c("TRUE" = "#80b1d3","FALSE" = "#bf812d")) +
  scale_y_continuous(trans = "log1p",
                     breaks = c(0, 1, 10, 100, 1000, 10000, 30000),
                     labels = scales::label_comma(),
                     expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Number of MAGs per sample–SGB",
       y = "Number of sample–SGB combinations") +
  theme_bw(base_size = 11) +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        axis.text = element_text(color = "black"),
        plot.caption = element_text(size = 9, hjust = 0))
p_MAG_distribution


### Visualization 2: Proportion of sample–SGB combinations with multiple MAGs across age categories
MAG_multi_age <- sample_SGB_MAG_count %>%
  filter(!is.na(Age_group)) %>%
  group_by(Age_group) %>%
  summarise(n_sample_SGB = n(),
            n_samples = n_distinct(sample2),
            n_multi_MAG = sum(n_MAGs >= 2),
            pct_multi_MAG =100 * mean(n_MAGs >= 2),
            max_MAGs = max(n_MAGs),
            .groups = "drop")

print(MAG_multi_age, n = Inf, width = Inf)

p_MAG_multi_age <- ggplot(MAG_multi_age,
                          aes(x = Age_group, y = pct_multi_MAG)) +
  geom_col(aes(fill = Age_group), width = 0.7) +
  geom_text(aes(label = paste0(
    n_multi_MAG, "/", n_sample_SGB,
    "\n(", sprintf("%.3f", pct_multi_MAG), "%)")),
    vjust = -0.3,size = 3) +
  scale_fill_manual(values = c("#8c510a", "#bf812d", "#dfc27d",
                               "#c7eae5", "#80cdc1", "#35978f", "#01665e")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.25))) +
  labs(x = "Age (months)",
       y = "Sample–SGB combinations with ≥2 MAGs (%)") +
  theme_bw(base_size = 11) +
  theme(panel.grid = element_blank(),
        axis.text = element_text(color = "black"),
        legend.position = "none")
p_MAG_multi_age


### Visualization 3: Which SGBs contain multiple MAGs within the same sample?
# Select the 15 SGBs with the most samples containing multiple MAGs
top_multi_SGB <- SGB_MAG_overview %>%
  filter(n_samples_multi_MAG > 0) %>%
  slice_max(order_by = n_samples_multi_MAG,n = 15,
            with_ties = FALSE) %>%
  mutate(SGB_label = paste0(
    SGB_ID, " | ",
    str_trunc(coalesce(Species_rep, "Unclassified"),
              width = 32) ),
    SGB_label = forcats::fct_reorder(SGB_label,n_samples_multi_MAG))

p_top_multi_SGB <- ggplot(top_multi_SGB,
                          aes(x = n_samples_multi_MAG,
                              y = SGB_label)) +
  geom_col(fill = "#80b1d3",width = 0.7) +
  geom_text(aes(label = n_samples_multi_MAG),
            hjust = -0.2,size = 3) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Number of samples with ≥2 MAGs",
       y = "SGB" ) +
  theme_bw(base_size = 10) +
  theme(panel.grid = element_blank(),
        axis.text = element_text(color = "black"))
p_top_multi_SGB




##### Supplementary Fig. S6c: Age-associated patterns of MAG strain heterogeneity in six representative infant gut bacterial species

### Step 1. Select 6 representative SGBs
library(tidyverse)
library(ggplot2)
library(writexl)
library(scales)

age_levels <- c("0", "0.5", "1", "6", "12", "24", "36")

### 1. Retain one H value per sample × SGB combination
sample_SGB_H_plot <- mag_age %>%
  filter(!is.na(sample2),
         !is.na(SGB_ID),
         !is.na(H_pct),
         !is.na(Age_group)) %>%
  mutate(Age_group = factor(as.character(Age_group),levels = age_levels)) %>%
  group_by(sample2, SGB_ID, Age_group) %>%
  summarise(H_pct = median(H_pct),
            n_MAGs = n_distinct(MAG),
            .groups = "drop") %>%
  left_join(ref_species %>%
              select(SGB_ID, Representative_genome, Species_rep),
            by = "SGB_ID") %>%
  mutate(Species = coalesce(Species_rep,paste0("Unclassified_", SGB_ID)))

### 2. Count samples for each SGB across age categories
SGB_selection <- sample_SGB_H_plot %>%
  group_by(SGB_ID, Species) %>%
  summarise(n_birth = sum(Age_group == "0"),
            n_0.5 = sum(Age_group == "0.5"),
            n_1 = sum(Age_group == "1"),
            n_6 = sum(Age_group == "6"),
            n_12 = sum(Age_group == "12"),
            n_24 = sum(Age_group == "24"),
            n_36 = sum(Age_group == "36"),
            n_total = n(),
            n_age_groups = n_distinct(Age_group),
            .groups = "drop") %>%
  mutate(n_early = n_birth + n_0.5 + n_1,
         min_early = pmin(n_birth, n_0.5, n_1))

### 3. Select SGBs with sufficient samples from birth to 1 month of age
eligible_SGB <- SGB_selection %>%
  filter(n_birth >= 5,
         n_0.5 >= 10,
         n_1 >= 10) %>%
  arrange(desc(min_early),
          desc(n_early))

cat("Number of eligible SGBs: ", nrow(eligible_SGB), "\n")

### 4. Check
selected_SGB <- eligible_SGB %>%
  slice_head(n = 15)

print(selected_SGB, n = Inf, width = Inf)


# Select the following 6 dominant species based on the literature
selected_SGB <- SGB_selection %>%
  filter(SGB_ID %in% c(
    "3833_35",  #   Escherichia coli
    "1466_5",  #    Bifidobacterium longum
    "1465_3",  #    Bifidobacterium breve
    "11841_1",  #   Veillonella parvula_A
    "1105_3",  #    Phocaeicola dorei
    "1486_1"  #    Bifidobacterium bifidum
  ))

print(selected_SGB, n = Inf, width = Inf)


### Step 2. Extract MAG heterogeneity for the six SGBs across all age categories
### Extract H for each sample containing a selected SGB
selected_SGB_H <- sample_SGB_H_plot %>%
  semi_join(selected_SGB,by = "SGB_ID") %>%
  mutate(SGB_label = paste0(Species,"\n(SGB ", SGB_ID, ")"))

### Summary statistics for each SGB × age category
selected_SGB_age_summary <- selected_SGB_H %>%
  group_by(SGB_ID,Species,SGB_label,Age_group) %>%
  summarise(n_samples = n_distinct(sample2),
            median_H = median(H_pct),
            Q1_H = quantile(H_pct, 0.25),
            Q3_H = quantile(H_pct, 0.75),
            mean_H = mean(H_pct),
            pct_H_below_0.5 = 100 * mean(H_pct < 0.5),
            .groups = "drop")

print(selected_SGB_age_summary,
      n = Inf,
      width = Inf)

### Step 3. Plot age-associated H patterns for the six species
### Sample counts for each age category in each panel
plot_n <- selected_SGB_H %>%
  count(SGB_label,Age_group,name = "n_samples")

age_colors <- c("0"= "#8c510a","0.5"= "#bf812d","1"= "#dfc27d","6"= "#c7eae5",
                "12"= "#80cdc1","24"= "#35978f","36"= "#01665e")

### Plot: H distributions for the six SGBs
p_selected_SGB_H <- ggplot(selected_SGB_H,
                           aes(x = Age_group,y = H_pct)) +
  geom_boxplot(aes(fill = Age_group),width = 0.6,outlier.shape = NA,
               alpha = 0.75,linewidth = 0.35) +
  geom_jitter(width = 0.16,height = 0,size = 0.45,alpha = 0.20,color = "grey30") +
  geom_hline(yintercept = 0.5,linetype = "dashed",color = "#D55E00",linewidth = 0.5) +
  geom_text(data = plot_n,
            aes(x = Age_group,
                y = Inf,
                label = paste0("n=", n_samples)),
            inherit.aes = FALSE,vjust = 1.2,size = 2.2) +
  facet_wrap(~ SGB_label,ncol = 3) +
  scale_fill_manual(values = age_colors) +
  scale_y_continuous(trans = scales::pseudo_log_trans(sigma = 0.002),
                     breaks = c(0, 0.001, 0.005, 0.01,
                                0.05, 0.1, 0.5, 1, 2),
                     expand = expansion(mult = c(0.02, 0.15))) +
  labs(x = "Age (months)",
       y = "MAG strain heterogeneity (%)") +
  theme_bw(base_size = 10) +
  theme(legend.position = "none",
        panel.grid = element_blank(),
        strip.background = element_rect(fill = "grey85",color = "grey70"),
        strip.text = element_text(size = 9,face = "italic"),
        axis.text.x = element_text(size = 8),
        axis.text.y = element_text(size = 8,color = "black"),
        axis.title = element_text(size = 11,color = "black"),
        panel.border = element_rect(color = "black",linewidth = 0.4))
p_selected_SGB_H

p_H_age# save as 4 * 3.2
p_H_low_age# save as 4 * 3.2
p_MAG_distribution #save as 3.2 * 3.2
p_MAG_multi_age #save as 4 * 3.2
p_top_multi_SGB#save as 4 * 3.2
p_selected_SGB_H##save as 9 * 7.2





### Fig. 2c Rate of change in SNV rate and identification of developmental turning points ############

meta_final#

colnames(meta_final)
test <- meta_final %>% subset(!is.na(Time_new2)) %>% as.data.frame()
str(test)
dim(test)# 6047

test$SNV_rate_mean
test$DOL

# Fit GAM: SNV rate ~ smooth(age)
gam_model <- mgcv::gam(SNV_rate_mean ~ s(DOL, bs = "cs"), data = test)
# snv_richness

# First derivative of the smooth with 95% CI
#remotes::install_github("gavinsimpson/gratia")
library("nanonext")
library("gratia")
library("mgcv")
derivs <- gratia::derivatives(gam_model, select = "s(DOL)", interval = "confidence")

# Compatibility shim: handle possible column name differences across gratia versions.
nm <- names(derivs)
if ("derivative" %in% nm)  names(derivs)[names(derivs) == "derivative"] <- ".derivative"
if ("lower" %in% nm)       names(derivs)[names(derivs) == "lower"]      <- ".lower_ci"
if ("upper" %in% nm)       names(derivs)[names(derivs) == "upper"]      <- ".upper_ci"

# Keep the derivative dataframe tidy.
deriv_df <- derivs %>%dplyr::select(DOL, .derivative, .lower_ci, .upper_ci)

# Turning points:
# 1) Maximum positive rate of change, representing the fastest increase.
peak1 <- deriv_df %>% slice_max(order_by = .derivative, n = 1)

# 2) Maximum negative rate of change, representing the fastest decrease.
peak3 <- deriv_df %>% slice_min(order_by = .derivative, n = 1)

# 3) Stabilization point: derivative close to 0 with confidence interval crossing 0;
# choose the point with the smallest absolute derivative.
deriv_df <- deriv_df %>%
  mutate(abs_deriv = abs(.derivative))

stable_zone <- deriv_df %>%
  filter(.lower_ci < 0 & .upper_ci > 0) %>% 
  slice_min(abs_deriv, n = 1)

# Combine turning points.
turning_points <- bind_rows(
  peak1 %>% mutate(type = "max increase"),
  stable_zone %>% mutate(type = "stable"),
  peak3 %>% mutate(type = "max decrease")
)
View(data.frame(turning_points))
print(turning_points)
# SNV_rate
#  DOL   .derivative   .lower_ci   .upper_ci type             abs_deriv
#  1  35.2  0.0000799     0.0000571   0.000103   max increase NA           
# 775.  -0.0000000371 -0.00000238  0.00000230 stable        0.0000000371
#   0   -0.000231     -0.000264   -0.000197   max decrease NA           


# Plot the first derivative with shaded 95% CI and vertical lines at turning points.
p_GAM_SNVrate_turningpoint_prediction <- ggplot(deriv_df, aes(x = DOL, y = .derivative)) +
  geom_line(color = "blue", size = 1) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), fill = "blue", alpha = 0.2) +
  geom_vline(data = turning_points, aes(xintercept = DOL, color = type),
             linetype = "dashed", size = 1) +
  scale_color_manual(values = c("max increase" = "red",
                                "stable" = "orange",
                                "max decrease" = "green")) +
  scale_x_continuous(breaks = seq(0, max(test$DOL, na.rm = TRUE), by = 12)) +
  labs(#title = "First derivative of SNV rate: three turning points",
    x = "Age (days)", 
    y = "Rate of change in SNV rate\t
       (d(SNV rate)/d(Age))", 
    color = "Turning Point") +
  # d(SNV rate)/d(Age) quantifies the instantaneous rate of change in SNV rate with age.
  theme_minimal(base_size = 11)+
  theme(legend.position = "top")+
  scale_x_continuous(
    breaks = seq(0, max(test$DOL, na.rm = TRUE), by = 180),
    expand = expansion(mult = c(0.01, 0.01))) 
p_GAM_SNVrate_turningpoint_prediction
# Save as 4 * 3.5








### Fig. 2d Rate of change in nucleotide diversity and identification of developmental turning points ############

meta_final#

# Fit GAM: nucleotide diversity ~ smooth(age)
gam_model <- mgcv::gam(pi_sample ~ s(DOL, bs = "cs"), data = test)


# First derivative of the smooth with 95% CI
#remotes::install_github("gavinsimpson/gratia")
derivs <- gratia::derivatives(gam_model, select = "s(DOL)", interval = "confidence")

# Compatibility shim: handle possible column name differences across gratia versions.
nm <- names(derivs)
if ("derivative" %in% nm)  names(derivs)[names(derivs) == "derivative"] <- ".derivative"
if ("lower" %in% nm)       names(derivs)[names(derivs) == "lower"]      <- ".lower_ci"
if ("upper" %in% nm)       names(derivs)[names(derivs) == "upper"]      <- ".upper_ci"

# Keep the derivative dataframe tidy.
deriv_df <- derivs %>%dplyr::select(DOL, .derivative, .lower_ci, .upper_ci)

# Turning points:
# 1) Maximum positive rate of change, representing the fastest increase.
peak1 <- deriv_df %>% slice_max(order_by = .derivative, n = 1)

# 2) Maximum negative rate of change, representing the fastest decrease.
peak3 <- deriv_df %>% slice_min(order_by = .derivative, n = 1)

# 3) Stabilization point: derivative close to 0 with confidence interval crossing 0;
# choose the point with the smallest absolute derivative.
deriv_df <- deriv_df %>%
  mutate(abs_deriv = abs(.derivative))

stable_zone <- deriv_df %>%
  filter(.lower_ci < 0 & .upper_ci > 0) %>% 
  slice_min(abs_deriv, n = 1)

# Combine turning points.
turning_points <- bind_rows(
  peak1 %>% mutate(type = "max increase"),
  stable_zone %>% mutate(type = "stable"),
  peak3 %>% mutate(type = "max decrease")
)
View(data.frame(turning_points))
print(turning_points)
# pi----- nucleotide diversity
# DOL  .derivative   .lower_ci   .upper_ci type            abs_deriv
# 35.2  0.0000795    0.0000631   0.0000958  max increase     NA          
# 739.   0.000000147 -0.00000134  0.00000163 stable        0.000000147
#   0   -0.000158    -0.000182   -0.000134   max decrease    NA      


# Plot the first derivative with shaded 95% CI and vertical lines at turning points.
p_GAM_nucl_diversity_turningpoint_prediction <- ggplot(deriv_df, aes(x = DOL, y = .derivative)) +
  geom_line(color = "blue", size = 1) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), fill = "blue", alpha = 0.2) +
  geom_vline(data = turning_points, aes(xintercept = DOL, color = type),
             linetype = "dashed", size = 1) +
  scale_color_manual(values = c("max increase" = "red",
                                "stable" = "orange",
                                "max decrease" = "green")) +
  scale_x_continuous(breaks = seq(0, max(test$DOL, na.rm = TRUE), by = 12)) +
  labs(#title = "First derivative of nucleotide diversity: three turning points",
    x = "Age (days)", 
    y = "Rate of change in nucleotide diversity\t
       (d(Nucleotide diversity)/d(Age))", 
    color = "Turning Point") +
  # d(Nucleotide diversity)/d(Age) quantifies the instantaneous rate of change in nucleotide diversity with age.
  theme_minimal(base_size = 11)+
  theme(legend.position = "top")+
  scale_x_continuous(
    breaks = seq(0, max(test$DOL, na.rm = TRUE), by = 180),
    expand = expansion(mult = c(0.01, 0.01))) 
p_GAM_nucl_diversity_turningpoint_prediction
# Save as 4 * 3.5

p_GAM_SNVrate_turningpoint_prediction
p_GAM_nucl_diversity_turningpoint_prediction





### Fig. 2e Bubble plots showing age-associated dynamics of SNV rate and relative abundance for the top 30 bacterial species ############


#### R code:

meta_final <- read_excel("meta_final.xlsx")
meta_final #
head(meta_final)
class(meta_final)

## Read sample-genome information
library(tidyverse)
library("readr")

all_samples.genome_info <- read_tsv("all_samples.genome_info.tsv", show_col_types = FALSE)
View(all_samples.genome_info)

colnames(genome_species_SNVs_merged)
table(genome_species_SNVs_merged$genome_sp %in% all_samples.genome_info$genome)
# TRUE -1790776
genome_species_SNVs_merged$genome <- genome_species_SNVs_merged$genome_sp
genome_species_SNVs_merged2 <- genome_species_SNVs_merged %>%
  left_join(all_samples.genome_info %>%
              dplyr::select(genome, length, breadth_minCov, sample2, coverage),
            by = c("sample2","genome")) %>% as.data.frame()
str(genome_species_SNVs_merged2)

# Calculate species-level SNV rate using callable-length weighting:
# total SNV counts divided by total effective callable genome length.
head(genome_species_SNVs_merged2)

# Calculate SNV rate for each sample × species pair.
library(dplyr)
sample_species_SNVs_rate  <- genome_species_SNVs_merged2 %>%
  
  # Calculate effective callable genome length.
  mutate(
    eff_len = length * breadth_minCov
  ) %>%
  
  # Aggregate by sample × species.
  group_by(sample2, Species) %>%
  summarise(
    
    # Sum SNV counts by mutation type.
    S_SNV_count = sum(S_SNV_richness, na.rm = TRUE),
    N_SNV_count = sum(N_SNV_richness, na.rm = TRUE),
    I_SNV_count = sum(I_SNV_richness, na.rm = TRUE),
    M_SNV_count = sum(M_SNV_richness, na.rm = TRUE),
    total_SNV_count = sum(total_SNV_richness, na.rm = TRUE),
    total_species_coverage = sum(coverage * eff_len, na.rm = TRUE),
    
    # Sum effective callable genome length.
    total_eff_len = sum(eff_len, na.rm = TRUE),
    
    .groups = "drop"
  ) %>%
  
  # Calculate SNV rate for each mutation type and total SNV rate.
  mutate(
    S_SNV_rate     = S_SNV_count / total_eff_len,
    N_SNV_rate     = N_SNV_count / total_eff_len,
    I_SNV_rate     = I_SNV_count / total_eff_len,
    M_SNV_rate     = M_SNV_count / total_eff_len,
    total_SNV_rate = total_SNV_count / total_eff_len,
    species_coverage = total_species_coverage / total_eff_len
  )

View(sample_species_SNVs_rate)
table(!is.na(sample_species_SNVs_rate$total_SNV_rate))
head(sample_species_SNVs_rate)

# Calculate coverage-based relative abundance within each sample.
sample_species_SNVs_rate <- sample_species_SNVs_rate %>%
  group_by(sample2) %>%
  mutate(species_coverage_pct = species_coverage / sum(species_coverage)) %>%
  ungroup()


###
meta_final #
sample_species_SNVs_rate #
dim(sample_species_SNVs_rate) # 353261 * 16

# Merge species-level SNV table with metadata.
sample_species_SNVs_rate_metainfo <- merge(sample_species_SNVs_rate,
                                           meta_final,
                                           by="sample2",
                                           all.x = T)
dim(sample_species_SNVs_rate_metainfo) # 353261 * 32
View(sample_species_SNVs_rate_metainfo)
table(sample_species_SNVs_rate_metainfo$Time_new2)

### Data preprocessing
library(tidyverse)
library(mgcv)
library(patchwork)
library(viridis)

# Copy data.
df <- sample_species_SNVs_rate_metainfo
colnames(df)

# Set age order.
age_levels <- c(0, 0.5, 1, 6, 12, 24, 36)

df <- df %>%
  mutate(
    age = as.numeric(Time_new2),
    age_factor = factor(age, levels = age_levels),
    SNV_rate = total_SNV_rate,
    abundance = species_coverage_pct  # Coverage-based relative abundance.
  )

# Check zero values.
table(df$abundance==0) # FALSE -- 353261
table(df$total_SNV_rate==0) # FALSE -- 353261

# 1) Keep sample-level metadata; each sample corresponds to one age group.
sample_meta <- df %>%
  distinct(sample2, age, age_factor)

# 2) Extract all detected species.
all_species <- df %>%
  distinct(Species)

# 3) Construct a complete sample × species matrix.
# Undetected species in a given sample are assigned zero SNV rate and zero abundance.
df_complete <- sample_meta %>%
  crossing(all_species) %>%
  left_join(
    df %>%
      select(sample2, Species, SNV_rate, abundance),
    by = c("sample2", "Species")
  ) %>%
  mutate(
    SNV_rate = replace_na(SNV_rate, 0),
    abundance = replace_na(abundance, 0)
  )

# Check whether the complete matrix was generated correctly.
length(unique(df_complete$Species)) # 1127
test1 <- df_complete %>%
  subset(sample2=="ERR1600426")
length(unique(test1$Species)) # 1127
sum(test1$abundance)



## Calculate species prevalence across samples.
colnames(df_complete)
colnames(df)
dim(df_complete)

# Prevalence: proportion of samples in which each species has non-zero abundance.
length(unique(df_complete$sample2)) # 5886
prevalence_df <- df_complete %>%
  group_by(Species) %>%
  summarise(
    prevalence = mean(abundance > 0),
    .groups = "drop"
  )

## Calculate longitudinal consistency: whether each species was detected in at least three age groups.
timepoint_df <- df_complete %>%
  group_by(Species, age) %>%
  summarise(
    detected = any(abundance > 0),
    .groups = "drop"
  ) %>%
  group_by(Species) %>%
  summarise(
    n_timepoints = sum(detected),
    .groups = "drop"
  )


#### Identify species with significant GAM age effects.
# Calculate GAM results for each species.
colnames(df_complete)
length(unique(df_complete$sample2)) # 5886 
length(unique(df_complete$Species)) # 1127
str(df_complete)
table(df_complete$age)
range(df_complete$abundance)
range(df_complete$SNV_rate)

test <- df_complete %>% subset(abundance==1)
test
length(unique(test$Species)) # 5
length(unique(test$sample2)) # 16

# Check whether genome_info.tsv contains only genomes with detectable SNVs,
# and whether genomes without SNVs are absent from the table.
test2 <- df_complete %>% subset(sample2=="SRR7217609")
table(test2$abundance==0)
table(test2$abundance==1)
# Conclusion: some samples are dominated by only one detected species.

table(is.na(gam_results$age))
table(is.na(gam_results$SNV_rate))
table(is.na(gam_results$abundance))
range(gam_results$SNV_rate)
range(gam_results$abundance)


## GAM analysis
gam_results1 <- df_complete %>%
  group_by(Species) %>%
  group_modify(~{
    tryCatch({
      model <- gam(
        SNV_rate ~ s(age, k=6) + log10(abundance + 1e-6),
        # In this GAM, SNV_rate is modeled as a nonlinear smooth function of age.
        # The model does not assume a linear relationship; the smooth term allows the data to determine the shape of the age trajectory.
        # k is the basis dimension and controls the maximum complexity of the smooth function.
        # Smaller k values allow simpler curves, whereas larger k values allow more flexibility but may increase overfitting risk.
        # A GAM is appropriate here because SNV rate may change nonlinearly across early-life development.
        data = .x,
        method = "REML"
      )
      s_table <- summary(model)$s.table
      tibble(
        F_value = s_table[1, "F"],
        P_age = s_table[1, "p-value"],
        Adj_R2 = summary(model)$r.sq
      )
    }, error = function(e) {
      tibble(F_value = NA, P_age = NA, Adj_R2 = NA)
    })
  }) %>%
  ungroup() %>%
  mutate(
    P_label = case_when(
      P_age < 0.001 ~ "***",
      P_age < 0.01  ~ "**",
      P_age < 0.05  ~ "*",
      TRUE ~ ""
    )
  )

gam_results1
table(gam_results1$P_age<0.05) # 432

sig_species <- gam_results1 %>%
  subset(P_age < 0.05) %>%
  pull(Species)



## Merge filtering information and select the top 30 species.
species_selection <- prevalence_df %>%
  left_join(timepoint_df, by = "Species") %>%
  left_join(dynamic_df, by = "Species") %>%
  filter(
    n_timepoints >= 3
  ) %>%
  arrange(desc(mean_abundance))

View(species_selection)
length(unique(species_selection$Species)) 

top30_species <- species_selection %>%
  subset(species_selection$Species %in% sig_species) %>%
  slice(1:30) %>%
  pull(Species)

top30_species


## Prepare data for the bubble plot.
plot_df <- df_complete %>%
  filter(Species %in% top30_species) %>%
  group_by(Species, age, age_factor) %>%
  summarise(mean_SNV_rate = mean(SNV_rate, na.rm = TRUE),
            mean_abundance = mean(abundance, na.rm = TRUE),
            .groups = "drop")

plot_df
range(plot_df$mean_abundance)
range(plot_df$mean_SNV_rate)


# Order species by mean abundance before clustering.
species_order <- species_selection %>%
  filter(Species %in% top30_species) %>%
  arrange(mean_abundance) %>%
  pull(Species)

plot_df$Species <- factor(plot_df$Species, levels = unique(species_order))

# Check duplicated species names.
species_order[duplicated(species_order)]


## Draw bubble plot.
library(RColorBrewer)
colnames(plot_df)
range(plot_df$mean_SNV_rate)



### 1. Prepare clustering matrix based on SNV rate and abundance.

# SNV-rate matrix in wide format.
snv_mat <- plot_df %>%
  select(Species, age, mean_SNV_rate) %>%
  pivot_wider(names_from = age, values_from = mean_SNV_rate, values_fill = 0) %>%
  as.data.frame()

# Relative-abundance matrix in wide format.
abun_mat <- plot_df %>%
  select(Species, age, mean_abundance) %>%
  pivot_wider(names_from = age, values_from = mean_abundance, values_fill = 0) %>%
  as.data.frame()

# Set Species as row names and remove the Species column.
rownames(snv_mat) <- snv_mat$Species
snv_mat$Species <- NULL

rownames(abun_mat) <- abun_mat$Species
abun_mat$Species <- NULL

# Row-scale each matrix by z-score to emphasize temporal patterns rather than absolute values.
snv_scaled <- t(scale(t(as.matrix(snv_mat))))
abun_scaled <- t(scale(t(as.matrix(abun_mat))))

# Replace NA values caused by constant rows with 0.
snv_scaled[is.na(snv_scaled)] <- 0
abun_scaled[is.na(abun_scaled)] <- 0

# Combine the two standardized matrices.
combined_mat <- cbind(snv_scaled, abun_scaled)

# Perform hierarchical clustering using Ward's minimum variance method.
hc_combined <- hclust(dist(combined_mat), method = "ward.D2")

# Extract clustered species order.
species_order_combined <- rownames(combined_mat)[hc_combined$order]


### 2. Set Species factor levels according to the clustered order.

plot_df_clustered <- plot_df %>%
  mutate(Species = factor(Species, levels = species_order_combined))


### 3. Draw the bubble plot.

p_bubble <- plot_df_clustered %>%
  filter(!is.na(age)) %>%
  ggplot(aes(x = age_factor, y = Species)) +
  geom_point(aes(size = mean_abundance,
                 color = mean_SNV_rate
  ),alpha = 0.9 ) +
  scale_size_continuous(name = "Relative abundance",
                        range = c(0, 10)
  ) +
  scale_color_gradient(low = "#d8daeb",
                       high = "#2d004b",
                       name = "SNV rate" ) +
  labs(x = "Age (months)",
       y = "Species (top 30)",
       title = "Age-associated dynamics of SNV rate across top 30 bacterial species") +
  theme_bw() +
  theme(axis.text.y = element_text(size = 8),
        plot.title = element_text(face = "bold", hjust = 0.5))

# Show plot.
print(p_bubble)


### Calculate the sign of correlation between SNV rate and age.
gam_results1 #

class(df_complete$age)
range(df_complete$SNV_rate)
range(df_complete$abundance)

cor_sign_df <- df_complete %>%
  subset(!is.na(age)) %>%
  filter(Species %in% top30_species) %>%
  group_by(Species) %>%
  summarise(rho = cor(SNV_rate, age, method = "spearman"),
            .groups = "drop") %>%
  mutate(cor_sign = ifelse(rho > 0, "+", ifelse(rho < 0, "-", "0")))

# Merge correlation direction into GAM results.
gam_results1 <- gam_results1 %>%
  left_join(cor_sign_df %>% dplyr::select(Species, cor_sign), by = "Species") 

# Check whether cor_sign was successfully added.
if(!"cor_sign" %in% names(gam_results1)) {
  gam_results1$cor_sign <- cor_sign_df$cor_sign[match(gam_results1$Species, cor_sign_df$Species)]
}


gam_results1$P_age2 <- ifelse(!is.na(gam_results1$P_age) & gam_results1$P_age < 2.2e-16,
                              2.2e-16,
                              formatC(signif(gam_results1$P_age, 2), format = "e", digits = 2))
table(gam_results1$P_age2==0)

gam_results1 <- gam_results1 %>%
  mutate(label = paste0(
    "P=", P_age2,
    ", R²=", round(Adj_R2, 2),
    ", ", cor_sign))


### Add GAM statistics.

### Ensure that the Species order in the GAM results matches the bubble plot.

# Convert Species to a factor with the clustered order.
gam_results <- gam_results1 %>%
  filter(Species %in% top30_species) %>%
  mutate(Species = factor(Species, levels = species_order_combined))

gam_results$Species

# Sort by factor level to align with the bubble plot.
gam_results <- gam_results %>% arrange(desc(Species))
View(gam_results)


### Right-side GAM statistics panel.

class(gam_results$P_age)

p_stats <- ggplot(gam_results,
                  aes(x = 1, y = Species)) +
  geom_text(aes(label = label), hjust = 0, size = 3) +
  xlim(1, 5) +
  theme_void() +
  labs(title = "GAM statistics") +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5)
  )


### Combine the bubble plot and the GAM statistics panel.
p_snvrate_relabun_top30species <- p_bubble + p_stats +
  plot_layout(widths = c(4, 1))

# Show plot.
print(p_snvrate_relabun_top30species)
# Save as 6.5 * 8.8





### Fig. 2f Bubble plots showing age-associated dynamics of SNV rate and observed N/S ratio for the top 30 genes ############

#### On the Linux server:


# Add gene_length, breadth_minCov and nucl_diversity columns from all_samples.gene_info.tsv
# to the filtered SNV table by matching the same gene and sample identifiers.

duckdb_cli

SET memory_limit='600GB';
SET threads=128;

COPY (
  SELECT
  snv.*,
  gi.gene_length,
  gi.breadth_minCov,
  gi.nucl_diversity
  FROM read_csv_auto(
    '/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain/final_result_20260105/filtered_SNVs_coverage5_with_genome_genename_final2.tsv',
    delim = '\t',
    header = TRUE,
    sample_size = -1
  ) snv
  
  LEFT JOIN read_csv_auto(
    '/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain/final_result_20260105/all_samples.gene_info.tsv',
    delim = '\t',
    header = TRUE,
    sample_size = -1
  ) gi
  
  ON snv.gene = gi.gene
  AND snv.sample2 = gi.sample2
  
)
TO '/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain/final_result_20260105/filtered_SNVs_coverage5_with_genome_genename_final3.tsv'
WITH (HEADER, DELIMITER '\t');

# Check output file.
ls -alh /mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain/final_result_20260105/filtered_SNVs_coverage5_with_genome_genename_final3.tsv
# 91 G



# Calculate SNV rate and observed nonsynonymous-to-synonymous SNV ratio
# for each sample × gene_name pair.
duckdb_cli

COPY (
  WITH snv_filtered AS (
    SELECT *
      FROM read_csv_auto(
        '/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain/final_result_20260105/filtered_SNVs_coverage5_with_genome_genename_final3.tsv',
        delim = '\t',
        header = TRUE,
        sample_size = -1
      )
    WHERE gene_name IS NOT NULL
    AND gene_name != ''
    AND gene IS NOT NULL
    AND gene != ''
  )
  
  SELECT
  gene_name,
  sample2,
  
  COUNT(*) AS SNV_count,
  
  SUM(CASE WHEN mutation_type = 'N' THEN 1 ELSE 0 END) AS SNV_N,
  SUM(CASE WHEN mutation_type = 'S' THEN 1 ELSE 0 END) AS SNV_S,
  
  CASE
  WHEN SUM(CASE WHEN gene_length IS NULL OR breadth_minCov IS NULL THEN 1 ELSE 0 END) > 0
  THEN NULL
  WHEN SUM(gene_length * breadth_minCov) <= 0
  THEN NULL
  ELSE COUNT(*) * 1.0 / (SUM(gene_length * breadth_minCov) + 1e-10)
  END AS SNV_rate,
  
  CASE
  WHEN SUM(CASE WHEN mutation_type = 'S' THEN 1 ELSE 0 END) = 0 THEN NULL
  ELSE SUM(CASE WHEN mutation_type = 'N' THEN 1 ELSE 0 END) * 1.0 /
    SUM(CASE WHEN mutation_type = 'S' THEN 1 ELSE 0 END)
  END AS NS_ratio,
  
  AVG(nucl_diversity) AS mean_pi
  
  FROM snv_filtered
  GROUP BY gene_name, sample2
)
TO '/mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain/final_result_20260105/gene_sample_SNVrate_NSratio.tsv'
WITH (HEADER, DELIMITER '\t');

# Check output file.
ls -alh /mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain/final_result_20260105/gene_sample_SNVrate_NSratio.tsv
# 1.4 G

less /mnt/data/ShuangPeng/Project/SNP/workplace/ELGG_results/instrain/final_result_20260105/gene_sample_SNVrate_NSratio.tsv




##### R code:

meta_final #
sample_species_SNVs_rate #
dim(sample_species_SNVs_rate) # 353261 * 16
gene_sample_SNVrate_NSratio.tsv #

# Read gene-level SNV summary table.
library("readr")
gene_sample_SNVrate_NSratio <- read_tsv("gene_sample_SNVrate_NSratio.tsv", show_col_types = FALSE)
View(gene_sample_SNVrate_NSratio)

colnames(gene_sample_SNVrate_NSratio)
table(!is.na(gene_sample_SNVrate_NSratio$mean_pi))# all T
table(!is.na(gene_sample_SNVrate_NSratio$NS_ratio))
table(!is.na(gene_sample_SNVrate_NSratio$SNV_rate))

# Set missing N/S ratio values to 0.
gene_sample_SNVrate_NSratio$NS_ratio <- ifelse(is.na(gene_sample_SNVrate_NSratio$NS_ratio)==TRUE,
                                               0,gene_sample_SNVrate_NSratio$NS_ratio)

# Check missing SNV-rate values.
test <- gene_sample_SNVrate_NSratio %>%
  subset(is.na(gene_sample_SNVrate_NSratio$SNV_rate)==TRUE)
dim(test)

# Check genes labeled as Unknown.
test <- gene_sample_SNVrate_NSratio %>%
  subset(gene_name=="Unknown")
dim(test)
View(test)



### Step 1: Build a clean GAM input table.
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(mgcv)
library(broom)

gene_gam_df <- gene_sample_SNVrate_NSratio %>%
  left_join(
    meta_final %>%
      dplyr::select(sample2, age = Time_new2),
    by = "sample2"
  ) %>%
  filter(!is.na(age)) %>%
  filter(!is.na(SNV_rate), !is.na(NS_ratio)) %>%
  filter(is.finite(SNV_rate), is.finite(NS_ratio)) %>%
  filter(SNV_rate > 0) %>%
  mutate(
    age = as.numeric(age),
    age_factor = factor(
      age,
      levels = c(0, 0.5, 1, 6, 12, 24, 36),
      labels = c("0", "0.5", "1", "6", "12", "24", "36")
    ),
    log_NS_ratio = log10(NS_ratio + 1e-6)
  )

View(gene_gam_df)


### Step 2: Fit GAM for each gene.
gam_gene_results <- gene_gam_df %>%
  group_by(gene_name) %>%
  group_modify(~{
    
    df <- .x
    
    # Set basis dimension according to the number of observed age groups, with a maximum of 6.
    k_use <- min(6, length(unique(df$age)) - 1)
    
    tryCatch({
      model <- gam(
        SNV_rate ~ s(age, k = k_use) + log_NS_ratio,
        data = df,
        method = "REML"
      )
      
      s_table <- summary(model)$s.table
      
      tibble(
        F_value = s_table[1, "F"],
        P_age = s_table[1, "p-value"],
        Adj_R2 = summary(model)$r.sq,
        n = nrow(df)
      )
      
    }, error = function(e) {
      tibble(
        F_value = NA_real_,
        P_age = NA_real_,
        Adj_R2 = NA_real_,
        n = nrow(df)
      )
    })
  }) %>%
  ungroup() %>%
  mutate(
    P_label = case_when(
      P_age < 0.001 ~ "***",
      P_age < 0.01  ~ "**",
      P_age < 0.05  ~ "*",
      TRUE ~ ""
    )
  )

View(gam_gene_results)


### Step 3: Select significant genes.
sig_genes <- gam_gene_results %>%
  filter(!is.na(P_age)) %>%
  filter(P_age < 0.05) %>%         # Significant age effect.
  filter(Adj_R2 > 0.05) %>%        # Sufficient model explanatory power.
  filter(n > 100)                  # Sufficient sample size.

View(sig_genes)


### Step 4: Summarize gene × age table for bubble plot.

# Build a clean gene-age summary table.
gene_age_df_clean <- gene_gam_df %>%
  group_by(gene_name, age, age_factor) %>%
  summarise(
    n_samples = n_distinct(sample2),
    mean_SNV_rate = mean(SNV_rate, na.rm = TRUE),
    mean_NS_ratio = mean(NS_ratio, na.rm = TRUE),
    median_SNV_rate = median(SNV_rate, na.rm = TRUE),
    median_NS_ratio = median(NS_ratio, na.rm = TRUE),
    .groups = "drop"
  )


# Select the top 30 genes by mean SNV rate among significant genes.
top30_genes <- gene_age_df_clean %>%
  filter(gene_name %in% sig_genes$gene_name) %>%
  arrange(desc(mean_SNV_rate)) %>%
  slice_head(n = 30) %>%
  pull(gene_name)


# Extract plotting data for the top 30 genes.
plot_gene_df <- gene_age_df_clean %>%
  filter(gene_name %in% top30_genes)



### Step 5: Cluster genes using SNV-rate and N/S-ratio trajectories.
snv_gene_mat <- plot_gene_df %>%
  dplyr::select(gene_name, age, mean_SNV_rate) %>%
  pivot_wider(
    names_from = age,
    values_from = mean_SNV_rate,
    values_fill = 0
  ) %>%
  as.data.frame()

ns_gene_mat <- plot_gene_df %>%
  dplyr::select(gene_name, age, mean_NS_ratio) %>%
  pivot_wider(
    names_from = age,
    values_from = mean_NS_ratio,
    values_fill = 0
  ) %>%
  as.data.frame()

rownames(snv_gene_mat) <- snv_gene_mat$gene_name
snv_gene_mat$gene_name <- NULL

rownames(ns_gene_mat) <- ns_gene_mat$gene_name
ns_gene_mat$gene_name <- NULL

snv_gene_scaled <- t(scale(t(as.matrix(snv_gene_mat))))
ns_gene_scaled <- t(scale(t(as.matrix(ns_gene_mat))))

snv_gene_scaled[is.na(snv_gene_scaled)] <- 0
ns_gene_scaled[is.na(ns_gene_scaled)] <- 0

combined_gene_mat <- cbind(snv_gene_scaled, ns_gene_scaled)

hc_gene <- hclust(dist(combined_gene_mat), method = "ward.D2")
gene_order_combined <- rownames(combined_gene_mat)[hc_gene$order]


### Step 6: Left-side bubble plot.
colnames(plot_gene_df)
plot_gene_df_clustered <- plot_gene_df %>%
  mutate(
    gene_name = factor(gene_name, levels = gene_order_combined),
    
    # Cap extreme N/S ratios to avoid oversized bubbles in visualization.
    NS_ratio_plot = ifelse(mean_NS_ratio > 5, 5, mean_NS_ratio)
  )

## Left-side bubble plot.
range(plot_gene_df_clustered$NS_ratio_plot)
range(plot_gene_df_clustered$mean_SNV_rate)

dim(plot_gene_df_clustered)
length(top30_genes)

test <- plot_gene_df_clustered %>%
  subset(gene_name %in% top30_genes)
dim(test)
range(test$NS_ratio_plot)
range(test$mean_SNV_rate)
View(test)

p_gene_bubble <- plot_gene_df_clustered %>%
  filter(gene_name %in% top30_genes) %>%
  ggplot(aes(x = age_factor, y = gene_name)
  ) +
  geom_point(
    aes(
      size = NS_ratio_plot,
      color = mean_SNV_rate
    ),
    alpha = 0.9
  ) +
  scale_size_continuous(
    name = "N/S ratio",
    range = c(0, 10)
  ) +
  scale_color_gradient(
    low = "#d8daeb",
    high = "#2d004b",
    limits = c(0, 0.26),
    name = "SNV rate"
  ) +
  labs(
    x = "Age (months)",
    y = "Gene",
    title = "Age-associated dynamics of gene-level SNV rate"
  ) +
  theme_bw() +
  theme(
    axis.text.y = element_text(size = 7),
    axis.text.x = element_text(size = 9),
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

p_gene_bubble


### Step 7: Add Spearman direction and draw the right-side GAM statistics panel.

## Calculate the Spearman correlation direction between gene-level SNV rate and age.
## GAMs model nonlinear associations and do not directly provide an overall positive or negative direction;
## therefore, Spearman rho is used here as an auxiliary trend-direction label.

cor_sign_df <- gene_gam_df %>%
  filter(gene_name %in% top30_genes) %>%
  group_by(gene_name) %>%
  summarise(
    rho = suppressWarnings(
      cor(SNV_rate, age, method = "spearman", use = "complete.obs")
    ),
    cor_sign = case_when(
      is.na(rho) ~ "NA",
      rho > 0 ~ "+",
      rho < 0 ~ "-",
      TRUE ~ "0"
    ),
    .groups = "drop"
  )

View(cor_sign_df)


## Prepare GAM results and trend-direction labels.
gam_results_plot <- gam_gene_results %>%
  filter(gene_name %in% top30_genes) %>%
  left_join(cor_sign_df, by = "gene_name") %>%
  mutate(
    gene_name = factor(gene_name, levels = gene_order_combined),
    
    P_age2 = case_when(
      is.na(P_age) ~ "NA",
      P_age < 2.2e-16 ~ "2.2e-16",
      TRUE ~ formatC(signif(P_age, 2), format = "e", digits = 2)
    ),
    
    label = paste0(
      "P=", P_age2,
      P_label,
      ", R²=", round(Adj_R2, 2),
      ", ", cor_sign
    )
  ) %>%
  arrange(gene_name)

View(gam_results_plot)


### Step 8: Right-side GAM statistics and trend-direction panel.
View(gam_gene_results)

p_gene_stats <- ggplot(
  gam_results_plot,
  aes(x = 1, y = gene_name)
) +
  geom_text(
    aes(label = label),
    hjust = 0,
    size = 3
  ) +
  xlim(1, 6.5) +
  theme_void() +
  labs(title = "GAM statistics") +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5)
  )

print(p_gene_stats)


### Step 9: Combine bubble plot and GAM statistics panel.
p_gene_GAM_SNPrate_top30 <- p_gene_bubble + p_gene_stats +
  plot_layout(widths = c(4, 1.5))

print(p_gene_GAM_SNPrate_top30)
# Save as 6.5 * 8.8

