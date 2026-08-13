module load PLINK/2.00-alpha2-x86_64_avx2

#Score file format: SNP A1 BETA


for PC in 0 2 4 6 8 10 12 14 16 ; do for ANCESTRY in african south_asian latin_american1 ; do for PHENO in CAD T2D ; do plink2 --1  --bfile data/all_chr_ukbb  --keep ancestry_keep_files/keep_"$ANCESTRY".txt  --out results/"$PHENO"_glm_"$ANCESTRY"_pc"$PC"_prs_10k --pheno phenotypes/"$PHENO"_ALL_UKBB.pheno  --score ../gwas_results/"$PHENO"_UKBB_ml_w_"$PC"_pc.clumped.top.10000.prs 1 2 3 --remove ancestry_keep_files/ancestry_duplicates_to_exclude_"$PHENO".txt ; done ; done ; done

for PC in 0 16 ; do for ANCESTRY in african south_asian latin_american1 ; do for PHENO in CAD T2D ; do plink2 --1  --bfile data/all_chr_ukbb  --keep ancestry_keep_files/keep_"$ANCESTRY".txt  --out results/"$PHENO"_lmm_"$ANCESTRY"_pc"$PC"_prs_10k --pheno phenotypes/"$PHENO"_ALL_UKBB.pheno  --score ../lmm_results/"$PHENO"_UKBB_lmm_w_"$PC"_pc.clumped.top.10000.prs  1 2 3 --remove ancestry_keep_files/ancestry_duplicates_to_exclude_"$PHENO".txt ; done ; done ; done

for PC in 0 2 4 6 8 10 12 14 16 ; do for PHENO in CAD T2D ; do plink2 --1  --bfile data/all_chr_ukbb  --keep ../new_non_sibling_cases/"$PHENO"_UKBB_included_individuals_age.txt --out results/"$PHENO"_glm_euro_holdout_pc"$PC"_prs_10k --pheno phenotypes/"$PHENO"_ALL_UKBB.pheno  --score ../gwas_results/"$PHENO"_UKBB_ml_w_"$PC"_pc.clumped.top.10000.prs 1 2 3 --remove ancestry_keep_files/ancestry_duplicates_to_exclude_"$PHENO".txt ; done ; done

for PC in 0 16 ;  do for PHENO in CAD T2D ; do plink2 --1  --bfile data/all_chr_ukbb  --keep  ../new_non_sibling_cases/"$PHENO"_UKBB_included_individuals_age.txt  --out results/"$PHENO"_lmm_euro_holdout_pc"$PC"_prs_10k --pheno phenotypes/"$PHENO"_ALL_UKBB.pheno  --score ../lmm_results/"$PHENO"_UKBB_lmm_w_"$PC"_pc.clumped.top.10000.prs  1 2 3 --remove ancestry_keep_files/ancestry_duplicates_to_exclude_"$PHENO".txt ; done ; done
