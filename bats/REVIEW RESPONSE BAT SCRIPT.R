# Following: https://benjjneb.github.io/dada2/tutorial_1_8.html

# Load in the required libraries; some may need to be installed first;
library(BiocManager)
library(phyloseq)
library(DECIPHER)
library(phangorn)
library(ggplot2)
library(plyr)
library(dplyr)
library(readr)
library(readxl)
library(vegan)
library(car)
library(tidyverse)
library(ape)
library(microbiome)
library(gridExtra)
library(ggpubr)
library(ggeasy)
library(RColorBrewer)

#### PHYLOSEQ

theme_set(theme_bw())

# Read in data
asv_mat <- read_tsv("ASVs_counts_Bats_bespokeCOI.tsv")
tax_mat <- read.csv("FinalMergedTaxonomy_bats.csv", header = TRUE)
samples_df <- read_excel("batDNA_metadata.xlsx")

# Define row names
asv_mat <- asv_mat %>%
  tibble::column_to_rownames("ASV")

tax_mat <- tax_mat %>%
  tibble::column_to_rownames("ASV")

samples_df <- samples_df %>%
  tibble::column_to_rownames("sample")

# Standardise control sample IDs to match the ASV table
rownames(samples_df)[rownames(samples_df) == "UOW_24_01_092"] <-
  "UOW-24-01-092"

rownames(samples_df)[rownames(samples_df) == "UOW_24_01_093"] <-
  "UOW-24-01-093"

rownames(samples_df)[rownames(samples_df) == "UOW_24_01_094"] <-
  "UOW-24-01-094"

# Check sample matching
missing_from_asv <- setdiff(
  rownames(samples_df),
  colnames(asv_mat)
)

missing_from_metadata <- setdiff(
  colnames(asv_mat),
  rownames(samples_df)
)

cat("\nMetadata samples missing from ASV table:\n")
print(missing_from_asv)

cat("\nASV samples missing from metadata:\n")
print(missing_from_metadata)

# Check control sample IDs
control_ids <- c(
  "UOW-24-01-092",
  "UOW-24-01-093",
  "UOW-24-01-094"
)

cat("\nControl IDs present in ASV table:\n")
print(control_ids %in% colnames(asv_mat))

cat("\nControl IDs present in metadata:\n")
print(control_ids %in% rownames(samples_df))

# Convert tables to matrices
asv_mat <- as.matrix(asv_mat)
tax_mat <- as.matrix(tax_mat)

# Construct phyloseq object
ASV <- otu_table(asv_mat, taxa_are_rows = TRUE)
TAX <- tax_table(tax_mat)
samples <- sample_data(samples_df)

ps <- phyloseq(ASV, TAX, samples)

ps

cat("\nNumber of samples in phyloseq:", nsamples(ps), "\n")
cat("Number of ASVs in phyloseq:", ntaxa(ps), "\n")

# Confirm controls are present in phyloseq
cat("\nControl samples present in phyloseq:\n")
print(control_ids %in% sample_names(ps))

# Calculate raw read counts
raw_counts <- colSums(ASV)
range(raw_counts)


# =========================================================
# DECONTAMINATION PIPELINE: BAT eDNA DATA
# Run before downstream taxonomic filtering
# =========================================================

library(decontam)
library(phyloseq)
library(dplyr)

# 1. Preserve the original phyloseq object

ps_raw <- ps

cat("Original dataset:\n")
print(ps_raw)

cat("Original ASVs:", ntaxa(ps_raw), "\n")
cat("Original samples:", nsamples(ps_raw), "\n")


# 2. Identify negative controls

meta <- data.frame(sample_data(ps_raw))

is_negative <- (
  as.character(meta$reproductive_status) %in%
    c("Extraction_Control", "PCR_Control") |
    as.character(meta$harvest_status) %in%
    c("Extraction_Control", "PCR_Control") |
    as.character(meta$collection_date) == "Sequench_Blank" |
    rownames(meta) %in% c(
      "UOW-24-01-092",
      "UOW-24-01-093",
      "UOW-24-01-094"
    )
)

is_negative[is.na(is_negative)] <- FALSE

sample_data(ps_raw)$is.neg <- is_negative

cat("\nNegative control classification:\n")
print(table(sample_data(ps_raw)$is.neg, useNA = "ifany"))

cat("\nSamples classified as negative controls:\n")
print(sample_names(ps_raw)[sample_data(ps_raw)$is.neg])

if (!any(sample_data(ps_raw)$is.neg)) {
  stop(
    "No negative controls identified. Check metadata ",
    "and sample names before running decontam."
  )
}


# 3. Prepare the dataset for decontam

ps_decontam <- prune_taxa(
  taxa_sums(ps_raw) > 0,
  ps_raw
)

zero_samples <- sample_names(ps_decontam)[
  sample_sums(ps_decontam) == 0
]

cat("\nZero-read samples excluded from decontam:\n")
print(zero_samples)

ps_decontam <- prune_samples(
  sample_sums(ps_decontam) > 0,
  ps_decontam
)

if (!any(sample_data(ps_decontam)$is.neg)) {
  stop(
    "No non-zero negative controls remain. ",
    "Check control sequencing depth before proceeding."
  )
}

cat("\nSamples entering decontam:",
    nsamples(ps_decontam), "\n")
cat("ASVs entering decontam:",
    ntaxa(ps_decontam), "\n")


# 4. Identify contaminant ASVs

contam_df <- decontam::isContaminant(
  ps_decontam,
  method = "prevalence",
  neg = "is.neg"
)

cat("\nDecontam classification:\n")
print(table(contam_df$contaminant, useNA = "ifany"))

n_contaminants <- sum(
  contam_df$contaminant,
  na.rm = TRUE
)

cat("\nContaminant ASVs identified:",
    n_contaminants, "\n")

# Save complete decontam results
contam_results <- data.frame(
  ASV = rownames(contam_df),
  contam_df,
  row.names = NULL,
  check.names = FALSE
)

write.csv(
  contam_results,
  "Bat_decontam_results.csv",
  row.names = FALSE
)


# 5. Extract and print contaminant ASVs with taxonomy

contaminant_asvs <- rownames(contam_df)[
  !is.na(contam_df$contaminant) &
    contam_df$contaminant
]

cat("\n========================================\n")
cat("CONTAMINANT ASVs IDENTIFIED BY DECONTAM\n")
cat("========================================\n")

if (length(contaminant_asvs) == 0) {
  
  cat("No contaminant ASVs identified by decontam.\n")
  
} else {
  
  # Extract taxonomy
  tax_df <- as.data.frame(tax_table(ps_decontam))
  
  # Match taxonomy and decontam results by ASV ID
  contaminant_taxonomy <- data.frame(
    ASV = contaminant_asvs,
    Genus = tax_df[contaminant_asvs, "Genus"],
    Species = tax_df[contaminant_asvs, "Species"],
    P_value = contam_df[contaminant_asvs, "p"],
    row.names = NULL
  )
  
  # Replace missing taxonomy labels for clearer printing
  contaminant_taxonomy$Genus[
    is.na(contaminant_taxonomy$Genus) |
      contaminant_taxonomy$Genus == ""
  ] <- "Unknown"
  
  contaminant_taxonomy$Species[
    is.na(contaminant_taxonomy$Species) |
      contaminant_taxonomy$Species == ""
  ] <- "Unknown"
  
  # Print directly in the R console
  print(contaminant_taxonomy, row.names = FALSE)
  
  # Save a copy
  write.csv(
    contaminant_taxonomy,
    "Bat_contaminant_ASVs.csv",
    row.names = FALSE
  )
}


# 6. Remove contaminant ASVs

ps_clean <- prune_taxa(
  !taxa_names(ps_decontam) %in% contaminant_asvs,
  ps_decontam
)

ps_clean <- prune_taxa(
  taxa_sums(ps_clean) > 0,
  ps_clean
)


# 7. Report filtering results

decontam_summary <- data.frame(
  Metric = c(
    "ASVs before decontam",
    "ASVs entering decontam",
    "Contaminant ASVs identified",
    "ASVs after decontam",
    "Samples before decontam",
    "Zero-read samples excluded",
    "Samples after decontam"
  ),
  Count = c(
    ntaxa(ps_raw),
    ntaxa(ps_decontam),
    n_contaminants,
    ntaxa(ps_clean),
    nsamples(ps_raw),
    length(zero_samples),
    nsamples(ps_clean)
  )
)

cat("\nDecontam summary:\n")
print(decontam_summary)

write.csv(
  decontam_summary,
  "Bat_decontam_summary.csv",
  row.names = FALSE
)


# 8. Set the cleaned dataset as the working object

ps <- ps_clean

cat("\nCleaned bat dataset:\n")
print(ps)

# =========================================================
# END OF DECONTAM PIPELINE
# Continue with existing DATA EXPLORATION section
# =========================================================

###########################################
# DATA EXPLORATION
###########################################

sample_names(ps)
rank_names(ps)
sample_variables(ps)

# Check phyla and filter 
table(tax_table(ps)[, "Phylum"], exclude = NULL)
# Define invertebrate phyla
invertebrate_phyla <- c(
  "Annelida",
  "Arthropoda",
  "Cnidaria",
  "Gastrotricha",
  "Mollusca",
  "Nematoda",
  "Platyhelminthes",
  "Porifera",
  "Rotifera",
  "Tardigrada",
  "Placozoa"
)

# Subset phyloseq object to invertebrates
ps_invertebrates <- subset_taxa(
  ps,
  Phylum %in% invertebrate_phyla
)


# Check the resulting subset
table(tax_table(ps_invertebrates)[, "Phylum"], exclude = NULL)

# Check samples and taxa retained
sample_names(ps_invertebrates)
ntaxa(ps_invertebrates)
nsamples(ps_invertebrates)

#subset to athropods 
ps_arthro <- subset_taxa(
  ps,
  !is.na(Phylum) & Phylum == "Arthropoda"
)

ps_arthro

# Exclude negative-control samples
ps0 <- subset_samples(
  ps_arthro,
  !reproductive_status %in% c("Extraction_Control", "PCR_Control") &
    !collection_date %in% c("Ex_Con", "PCR_Con", "Sequench_Blank")
)

# Remove taxa with zero reads after excluding controls
ps0 <- prune_taxa(taxa_sums(ps0) > 0, ps0)

# Check filtered dataset
ps0
nsamples(ps0)
ntaxa(ps0)
# Count unique species
species_names <- as.character(tax_table(ps)[, "Species"])

# Exclude missing and unclassified species
species_names <- species_names[
  !is.na(species_names) &
    species_names != "" &
    !grepl("unclassified|uncultured|unknown|unidentified", species_names,
           ignore.case = TRUE)
]

cat("Number of identified species:", length(unique(species_names)), "\n")

# Compute prevalence of each ASV
prevdf <- apply(
  X = otu_table(ps0),
  MARGIN = ifelse(taxa_are_rows(ps0), yes = 1, no = 2),
  FUN = function(x) sum(x > 0)
)

# Add taxonomy and total read counts
prevdf <- data.frame(
  Prevalence = prevdf,
  TotalAbundance = taxa_sums(ps0),
  tax_table(ps0)
)

# Summarise prevalence by taxonomic rank
plyr::ddply(prevdf, "Phylum", function(df1) {
  cbind(mean(df1$Prevalence), sum(df1$Prevalence))
})

plyr::ddply(prevdf, "Order", function(df1) {
  cbind(mean(df1$Prevalence), sum(df1$Prevalence))
})

plyr::ddply(prevdf, "Class", function(df1) {
  cbind(mean(df1$Prevalence), sum(df1$Prevalence))
})

plyr::ddply(prevdf, "Family", function(df1) {
  cbind(mean(df1$Prevalence), sum(df1$Prevalence))
})

plyr::ddply(prevdf, "Genus", function(df1) {
  cbind(mean(df1$Prevalence), sum(df1$Prevalence))
})

plyr::ddply(prevdf, "Species", function(df1) {
  cbind(mean(df1$Prevalence), sum(df1$Prevalence))
})

# Check final dataset and set as working object
ps0
ps <- ps0
ps


#create subset for harvest investigation later on 

harvest_subset <- subset_samples(
  ps0,
  reproductive_status == "Female_Lactating" &
    harvest_status %in% c("Pre", "Post")
)

# Remove samples with zero reads
harvest_subset <- prune_samples(
  sample_sums(harvest_subset) > 0,
  harvest_subset
)

# Remove ASVs with zero reads
harvest_subset <- prune_taxa(
  taxa_sums(harvest_subset) > 0,
  harvest_subset
)

# Set Pre before Post
sample_data(harvest_subset)$harvest_status <- factor(
  sample_data(harvest_subset)$harvest_status,
  levels = c("Pre", "Post")
)

# Check retained samples and ASVs
cat("\nLactating female harvest dataset:\n")
print(harvest_subset)

cat("\nSamples per harvest status:\n")
print(table(sample_data(harvest_subset)$harvest_status))

cat("\nReproductive status check:\n")
print(table(sample_data(harvest_subset)$reproductive_status))

cat("\nNumber of ASVs retained:\n")
print(ntaxa(harvest_subset))

# Create a sample sum table to look at coverage metrics
sample_sums(ps)
sample_sum_df <- data.frame(sum=sample_sums(ps))
ggplot(sample_sum_df, aes(x = sum)) +
  geom_histogram(color = "black", fill = "indianred", binwidth = 2500) +
  ggtitle("Distribution of sample sequencing depth") +
  xlab("Read counts") +
  theme(axis.title.y = element_blank())
write.csv(sample_sums(ps),"LibraryReads_Per_Sample.csv") #outputs a coverage csv file

# Look for skew in coverage across sample types
set.seed(711)
DATA.2 <- ps  

df = as.data.frame(sample_data(DATA.2))
df$LibrarySize = sample_sums(DATA.2)
df = df[order(df$LibrarySize),]
df$Index = seq(nrow(df))

#Plot ordered library size & coloured by 'collection method'  # REPLACE COLLECTION METHOD WITH YOUR VARIABLE/S OF INTEREST
level_order2 <- c('Female_Lactating', 'Female_Pregnant', 'Male')  # REPLACE WITH YOUR NAMED VARIABLES OF INTEREST IN A GIVEN COLUMN FROM METADATA FILE

ggplot(data=df, aes(x=Index, y=LibrarySize, colour= reproductive_status))+  # REPLACE COLLECTION METHOD WITH YOUR COLUMN HEADING FOR VARIABLE/S OF INTEREST
  geom_point(size =2.5)+
  facet_wrap(~ factor(reproductive_status, level = level_order2)) +
  theme(strip.background = element_blank(), strip.text.x = element_blank()) +
  scale_color_manual(values = c(  "Female_Lactating" = "#E69F00",   # orange-ish, friendly to colorblind
                                  "Female_Pregnant" = "#0072B2",    # blue
                                  "Male" = "#D55E00" )) +
  scale_y_continuous(trans='sqrt')

#Plot ordered library size & coloured by 'collection method'  # REPLACE COLLECTION METHOD WITH YOUR VARIABLE/S OF INTEREST
level_order3 <- c('Pre', 'Post')

ggplot(data = df, aes(x = Index, y = LibrarySize, colour = harvest_status)) +
  geom_point(size = 2.5) +
  facet_wrap(
    ~ factor(harvest_status, levels = level_order3),
    scales = "free_x",
    strip.position = "top",
    ncol = 2,
    nrow = 2
  ) +
  theme_minimal() +
  theme(
    strip.background = element_blank(),
    strip.text.x = element_text(size = 12, face = "bold"),
    axis.text.x = element_text(angle = 90, vjust = 0.5)
  ) +
  scale_color_manual(values = c(
    "Pre"  = "#4CAF50",   # Mid Green
    "Post" = "#654321"    # Dark Brown
  )) +
  scale_y_continuous(trans = 'sqrt') +
  labs(
    title = "Library Size by Harvest Status",
    y = "Library Size (sqrt)",
    x = "Sample Index"
  )

###########################################
# EXPLORING THE TAXONOMIC DIVERSITY
###########################################

# Counts of ASVs assigned to each taxonomic rank
table(phyloseq::tax_table(ps)[, "Phylum"], exclude = NULL)
table(phyloseq::tax_table(ps)[, "Class"], exclude = NULL)
table(phyloseq::tax_table(ps)[, "Order"], exclude = NULL)
table(phyloseq::tax_table(ps)[, "Family"], exclude = NULL)
table(phyloseq::tax_table(ps)[, "Genus"], exclude = NULL)
table(phyloseq::tax_table(ps)[, "Species"], exclude = NULL)


# Convert taxonomy table to a data frame
tax_df <- as.data.frame(as(phyloseq::tax_table(ps), "matrix"))

# Exclude missing or unclassified species names
identified_species <- tax_df %>%
  filter(
    !is.na(Species),
    Species != "",
    !grepl(
      "unclassified|uncultured|unknown|unidentified",
      Species,
      ignore.case = TRUE
    )
  )

# Number of unique identified species overall
cat(
  "\nNumber of unique identified species:",
  length(unique(identified_species$Species)),
  "\n"
)


# Number of unique species within each taxonomic group

# Species per Class
species_by_class <- identified_species %>%
  distinct(Class, Species) %>%
  count(Class, name = "Number_of_species") %>%
  arrange(desc(Number_of_species))

print(species_by_class)


# Species per Order
species_by_order <- identified_species %>%
  distinct(Order, Species) %>%
  count(Order, name = "Number_of_species") %>%
  arrange(desc(Number_of_species))

print(species_by_order)


# Species per Family
species_by_family <- identified_species %>%
  distinct(Family, Species) %>%
  count(Family, name = "Number_of_species") %>%
  arrange(desc(Number_of_species))

print(species_by_family)


# Species per Genus
species_by_genus <- identified_species %>%
  distinct(Genus, Species) %>%
  count(Genus, name = "Number_of_species") %>%
  arrange(desc(Number_of_species))

print(species_by_genus)

# Get the Species column from the taxonomy table
species_column <- phyloseq::tax_table(ps)[, "Species"]
# Count how many unique entries (species) are present
length(unique(species_column))
# Get the count of each species
species_count <- table(species_column)
# Display the result
species_count


#Basic bar graphs based on taxonomic group
plot_bar(ps, fill = "Class") +
  geom_bar(aes(color=Class, fill=Class), stat="identity", position="stack")
plot_bar(ps, fill = "Order") +
  geom_bar(aes(color=Order, fill=Order), stat="identity", position="stack")
# THESE GENERALLY GET LESS USEFUL AS YOU CHANGE PHYLUM TO CLASS, ORDER, ETC.

#pie chart of proportions
# Pie chart of proportions by Phylum
# Extract the phylum-level taxonomy
phylum_table <- table(tax_table(ps)[, "Phylum"])
# Convert to a data frame for plotting
phylum_df <- as.data.frame(phylum_table)
colnames(phylum_df) <- c("Phylum", "Count")
# Compute proportions and create new labels for the legend
phylum_df <- phylum_df %>%
  mutate(Proportion = Count / sum(Count),
         LegendLabel = paste0(Phylum, " (", round(Proportion * 100, 1), "%)"))
# Plot pie chart with percentage-included legend for Phylum
ggplot(phylum_df, aes(x = "", y = Proportion, fill = LegendLabel)) +
  geom_col(width = 1, color = "white") +
  coord_polar(theta = "y") +
  labs(title = "Proportion of Taxa by Phylum") +
  theme_void() +
  theme(legend.position = "right")
# Pie chart of proportions by Family
# Extract the family-level taxonomy
family_table <- table(tax_table(ps)[, "Family"])

# Convert to a data frame for plotting
family_df <- as.data.frame(family_table)
colnames(family_df) <- c("Family", "Count")

# Compute proportions and create new labels for the legend
family_df <- family_df %>%
  mutate(Proportion = Count / sum(Count),
         LegendLabel = paste0(Family, " (", round(Proportion * 100, 1), "%)"))

# Plot pie chart with percentage-included legend for Family
ggplot(family_df, aes(x = "", y = Proportion, fill = LegendLabel)) +
  geom_col(width = 1, color = "white") +
  coord_polar(theta = "y") +
  labs(title = "Proportion of Taxa by Family") +
  theme_void() +
  theme(legend.position = "right")


# ==============================
# Order-level taxonomy
# ==============================

# Extract the order-level taxonomy
order_table <- table(
  phyloseq::tax_table(ps)[, "Order"],
  exclude = NULL
)

# Convert to a data frame
order_df <- as.data.frame(order_table)
colnames(order_df) <- c("Order", "Count")

# Compute proportions, percentages, and legend labels
order_df <- order_df %>%
  dplyr::mutate(
    Proportion = Count / sum(Count),
    Percentage = round(Proportion * 100, 1),
    LegendLabel = paste0(Order, " (", Percentage, "%)")
  )

# Print order names, counts, and percentages
print(order_df %>% dplyr::select(Order, Count, Percentage))

# Plot pie chart for Order
ggplot(order_df, aes(x = "", y = Proportion, fill = LegendLabel)) +
  geom_col(width = 1, color = "white") +
  coord_polar(theta = "y") +
  labs(
    title = "Proportion of Taxa by Order",
    fill = "Order"
  ) +
  theme_void() +
  theme(legend.position = "right")


# ==============================
# Class-level taxonomy
# ==============================

# Extract the class-level taxonomy
class_table <- table(
  phyloseq::tax_table(ps)[, "Class"],
  exclude = NULL
)

# Convert to a data frame
class_df <- as.data.frame(class_table)
colnames(class_df) <- c("Class", "Count")

# Compute proportions, percentages, and legend labels
class_df <- class_df %>%
  dplyr::mutate(
    Proportion = Count / sum(Count),
    Percentage = round(Proportion * 100, 1),
    LegendLabel = paste0(Class, " (", Percentage, "%)")
  )

# Print class names, counts, and percentages
print(class_df %>% dplyr::select(Class, Count, Percentage))

# Plot pie chart for Class
ggplot(class_df, aes(x = "", y = Proportion, fill = LegendLabel)) +
  geom_col(width = 1, color = "white") +
  coord_polar(theta = "y") +
  labs(
    title = "Proportion of Taxa by Class",
    fill = "Class"
  ) +
  theme_void() +
  theme(legend.position = "right")



# IF SOME SAMPLES HAVE REALLY HIGH ABUNDANCE COMPARED TO OTHERS, MAY LIKE TO RAREFY:
# this is just part of data exploration for now, to understand the data
ps_rare1 <- rarefy_even_depth(ps, sample.size=300,rngseed=7,replace=FALSE,trimOTUs=TRUE,verbose=TRUE) # If removed taxon
# Try different values of sample.size
ps_rare1 # run this value to see how many taxa and samples are left when you reduced the dataset down to the abundance set by sample.size
# Replot and see what it looks like
plot_bar(ps_rare1, fill = "Class") +
  geom_bar(aes(color=Class, fill=Class), stat="identity", position="stack")
# Plot will now show abundance (at x reads) across samples, with x = the value you set for sample.size

## LET'S LOOK AT THE TOP 20 HITS IN TERMS OF 20 relative abundance for unrarefied data w/o humans:
ps_rel_abund <- phyloseq::transform_sample_counts(ps, function(x){x / sum(x)})
ps_rel_abund
head(otu_table(ps_rel_abund))

top20 <- names(sort(taxa_sums(ps_rel_abund), decreasing=TRUE))[1:20]
ps.top20 <- transform_sample_counts(ps_rel_abund, function(OTU) OTU/sum(OTU))
ps.top20 <- prune_taxa(top20, ps.top20)
ps.top20
tax_table(ps.top20)


# If the above throws an error it's because samples in the metadata spreadsheet have 0 ASV counts for all ASVs and need to be removed from metadata file
plot_bar(ps.top20, x="Sample", fill="Phylum") + facet_wrap(~reproductive_status, scales="free_x") + labs(x="Sample names",y="Relative abundance")
plot_bar(ps.top20, x="Sample", fill="Class") + facet_wrap(~reproductive_status, scales="free_x") + labs(x="Sample names",y="Relative abundance")
plot_bar(ps.top20, x="Sample", fill="Order") + facet_wrap(~reproductive_status, scales="free_x") + labs(x="Sample names",y="Relative abundance")
plot_bar(ps.top20, x="Sample", fill="Family") + facet_wrap(~reproductive_status, scales="free_x") + labs(x="Sample names",y="Relative abundance")
plot_bar(ps.top20, x="Sample", fill="Genus") + facet_wrap(~reproductive_status, scales="free_x") + labs(x="Sample names",y="Relative abundance")
plot_bar(ps.top20, x="Sample", fill="Species") + facet_wrap(~reproductive_status, scales="free_x") + labs(x="Sample Names",y="Relative Abundance")

plot_bar(ps.top20, x="Sample", fill="Phylum") + facet_wrap(~harvest_status, scales="free_x") + labs(x="Sample names",y="Relative abundance")
plot_bar(ps.top20, x="Sample", fill="Class") + facet_wrap(~harvest_status, scales="free_x") + labs(x="Sample names",y="Relative abundance")
plot_bar(ps.top20, x="Sample", fill="Order") + facet_wrap(~harvest_status, scales="free_x") + labs(x="Sample names",y="Relative abundance")
plot_bar(ps.top20, x="Sample", fill="Family") + facet_wrap(~harvest_status, scales="free_x") + labs(x="Sample names",y="Relative abundance")
plot_bar(ps.top20, x="Sample", fill="Genus") + facet_wrap(~harvest_status, scales="free_x") + labs(x="Sample names",y="Relative abundance")
plot_bar(ps.top20, x="Sample", fill="Species") + facet_wrap(~harvest_status, scales="free_x") + labs(x="Sample names",y="Relative abundance")

#overall top species
# Overall top 20 species

# Plot the top 20 species across all samples
plot_bar(ps.top20, x = "Sample", fill = "Species") +
  labs(
    title = "Top 20 Most Abundant Species (All Samples)",
    x = "Sample Names",
    y = "Relative Abundance"
  ) +
  theme(
    axis.text.x = element_text(angle = 90, hjust = 1),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal"
  )

# Extract species in the order used by the plot legend
species_order <- levels(
  factor(as.character(tax_table(ps.top20)[, "Species"]))
)

# Create list of ASVs, species, and total abundance
top20_species_list <- data.frame(
  ASV = taxa_names(ps.top20),
  Species = as.character(tax_table(ps.top20)[, "Species"]),
  Total_Abundance = taxa_sums(ps.top20)
) %>%
  dplyr::mutate(
    Species = factor(Species, levels = species_order)
  ) %>%
  dplyr::arrange(Species)

# Print list in graph legend order
print(top20_species_list, row.names = FALSE)

###########################################
#RAREFACTION CURVES # not normalised
mycol <- c(
  "Pre"  = "#4CAF50",   # Mid Green
  "Post" = "#654321",
  "Female_Lactating" = "#E69F00",   # orange-ish, friendly to colorblind
  "Female_Pregnant" = "#0072B2",    # blue
  "Male" = "#D55E00"
)
rarecurve(t(asv_mat), step=100, col=mycol, lwd=2, ylab="ASVs", label=F, color=T, xlim=c(0,60000))
legend("topright", levels(mycol), lty=1, title="Reproductive Status", lwd=2)
# legend doesn't work; need to add manually?

#############################################
### SACs    # not normalised

#install.packages("remotes")
#remotes::install_github("adrientaudiere/MiscMetabar")
install.packages("MiscMetabar")
library("MiscMetabar")

p_repro <- accu_plot(ps, "reproductive_status", add_nb_seq = TRUE, by.fact = TRUE, step = 10)
p_repro +
  scale_color_manual(values = c("Female_Lactating" = "cornflowerblue", "Female_Pregnant" = "brown1", "Male" = 'green'))

p_harvest <- accu_plot(ps, "harvest_status", add_nb_seq = TRUE, by.fact = TRUE, step = 10)
p_harvest +
  scale_color_manual(values = c("Pre"  = "#4CAF50",   # Mid Green
                                "Post" = "#000000"))  # Black
# see https://rdrr.io/github/adrientaudiere/MiscMetabar/man/accu_plot.html

###########################################
# ALPHA DIVERSITY
# Full dataset for reproductive status
# Lactating females only for harvest status
# Shannon diversity
###########################################

library(phyloseq)
library(ggplot2)
library(dplyr)

# Estimate Shannon alpha diversity
alpha_div <- estimate_richness(
  ps,
  measures = "Shannon"
)

# Combine alpha diversity with sample metadata
alpha_div$samplename <- rownames(alpha_div)

geo_data <- data.frame(sample_data(ps))
geo_data$samplename <- rownames(geo_data)

geo_data <- merge(
  geo_data,
  alpha_div,
  by = "samplename"
)


###########################################
# 1. REPRODUCTIVE STATUS
# Full cleaned dataset
###########################################

repro_data <- geo_data %>%
  filter(
    reproductive_status %in% c(
      "Female_Lactating",
      "Female_Pregnant",
      "Male"
    ),
    !is.na(Shannon)
  ) %>%
  mutate(
    reproductive_status = factor(
      reproductive_status,
      levels = c(
        "Female_Lactating",
        "Female_Pregnant",
        "Male"
      )
    )
  )

# Descriptive statistics
cat("\n========== REPRODUCTIVE STATUS ==========\n")
cat("\nShannon diversity: descriptive statistics\n")

repro_summary <- repro_data %>%
  group_by(reproductive_status) %>%
  summarise(
    n = n(),
    mean_Shannon = mean(Shannon),
    SD = sd(Shannon),
    median_Shannon = median(Shannon),
    IQR_Shannon = IQR(Shannon),
    .groups = "drop"
  )

print(repro_summary)

# Welch's one-way ANOVA
cat("\nWelch's one-way ANOVA:\n")

repro_welch <- oneway.test(
  Shannon ~ reproductive_status,
  data = repro_data,
  var.equal = FALSE
)

print(repro_welch)

# Pairwise Welch t-tests with Holm correction
cat("\nPairwise Welch t-tests (Holm-adjusted p-values):\n")

repro_pairwise <- pairwise.t.test(
  x = repro_data$Shannon,
  g = repro_data$reproductive_status,
  p.adjust.method = "holm",
  pool.sd = FALSE
)

print(repro_pairwise)

# Plot Shannon diversity by reproductive status
ggplot(
  repro_data,
  aes(
    x = reproductive_status,
    y = Shannon,
    color = reproductive_status
  )
) +
  geom_point(
    size = 4,
    alpha = 0.5
  ) +
  geom_smooth(
    aes(group = 1),
    method = "glm",
    se = FALSE,
    color = "lightgray",
    linetype = "dashed"
  ) +
  scale_color_manual(values = c(
    "Female_Lactating" = "#E69F00",
    "Female_Pregnant" = "#0072B2",
    "Male" = "#D55E00"
  )) +
  scale_x_discrete(labels = c(
    "Female_Lactating" = "Female (Lactating)",
    "Female_Pregnant" = "Female (Pregnant)",
    "Male" = "Male"
  )) +
  theme_minimal() +
  labs(
    title = "",
    x = "Reproductive Status",
    y = "Alpha Diversity (Shannon)"
  ) +
  theme(legend.position = "none")



###########################################
# 2. HARVEST STATUS
# Lactating females ONLY
###########################################

geo_data_lactating <- geo_data %>%
  filter(
    reproductive_status == "Female_Lactating",
    harvest_status %in% c("Pre", "Post"),
    !is.na(Shannon)
  ) %>%
  mutate(
    harvest_status = factor(
      harvest_status,
      levels = c("Pre", "Post")
    )
  )

# Check sample numbers
cat("\n========== HARVEST STATUS ==========\n")
cat("\nSamples per harvest status:\n")
print(table(geo_data_lactating$harvest_status))

# Descriptive statistics
cat("\nShannon diversity: descriptive statistics\n")

harvest_summary <- geo_data_lactating %>%
  group_by(harvest_status) %>%
  summarise(
    n = n(),
    mean_Shannon = mean(Shannon),
    SD = sd(Shannon),
    median_Shannon = median(Shannon),
    IQR_Shannon = IQR(Shannon),
    .groups = "drop"
  )

print(harvest_summary)

# Welch's independent-samples t-test
cat("\nWelch's t-test: Pre vs Post harvest\n")

harvest_test <- t.test(
  Shannon ~ harvest_status,
  data = geo_data_lactating,
  var.equal = FALSE
)

print(harvest_test)

# Plot Shannon diversity by harvest status
ggplot(
  geo_data_lactating,
  aes(
    x = harvest_status,
    y = Shannon,
    color = harvest_status
  )
) +
  geom_point(
    size = 4,
    alpha = 0.5
  ) +
  geom_smooth(
    aes(group = 1),
    method = "glm",
    se = FALSE,
    color = "lightgray",
    linetype = "dashed"
  ) +
  scale_color_manual(values = c(
    "Pre" = "#4CAF50",
    "Post" = "saddlebrown"
  )) +
  theme_minimal() +
  labs(
    title = "",
    x = "Harvest Status",
    y = "Alpha Diversity (Shannon)",
    color = "Harvest Status"
  )

################################################################
# ORDINATION -- NORMALISED / RAREFIED DATA
################################################################

library(phyloseq)
library(vegan)
library(ggplot2)

set.seed(711)

# Inspect the normalised/rarefied phyloseq object
ps_rare1

# Extract sample metadata
sample_data_ps <- data.frame(sample_data(ps_rare1))

# Set factor levels
sample_data_ps$reproductive_status <- factor(
  sample_data_ps$reproductive_status,
  levels = c(
    "Female_Lactating",
    "Female_Pregnant",
    "Male",
    "PCR_Control",
    "Extraction_Control"
  )
)

sample_data_ps$harvest_status <- factor(
  sample_data_ps$harvest_status,
  levels = c(
    "Pre",
    "Post",
    "PCR_Control",
    "Extraction_Control"
  )
)

# Update metadata in phyloseq object
sample_data(ps_rare1) <- sample_data(sample_data_ps)


################################################################
# 1. PCoA BY REPRODUCTIVE STATUS
#    Biological samples only
################################################################

ps_pcoa_repro <- subset_samples(
  ps_rare1,
  reproductive_status %in% c(
    "Female_Lactating",
    "Female_Pregnant",
    "Male"
  )
)

ps_pcoa_repro <- prune_taxa(
  taxa_sums(ps_pcoa_repro) > 0,
  ps_pcoa_repro
)

# Check group sizes
cat("\nPCoA reproductive sample sizes:\n")
print(table(sample_data(ps_pcoa_repro)$reproductive_status))

# Bray-Curtis PCoA
pcoa_repro <- ordinate(
  ps_pcoa_repro,
  method = "MDS",
  distance = "bray"
)

p_repro <- plot_ordination(
  ps_pcoa_repro,
  pcoa_repro,
  type = "samples",
  color = "reproductive_status"
) +
  geom_point(size = 4) +
  stat_ellipse(
    aes(
      group = reproductive_status,
      colour = reproductive_status
    ),
    type = "t",
    level = 0.95,
    linewidth = 0.8,
    na.rm = TRUE
  ) +
  theme_bw() +
  theme(legend.position = "right") +
  scale_color_manual(
    values = c(
      "Female_Lactating" = "#E69F00",
      "Female_Pregnant" = "#0072B2",
      "Male" = "#D55E00"
    ),
    breaks = c(
      "Female_Lactating",
      "Female_Pregnant",
      "Male"
    ),
    labels = c(
      "Female_Lactating" = "Female (Lactating)",
      "Female_Pregnant" = "Female (Pregnant)",
      "Male" = "Male"
    ),
    drop = TRUE
  ) +
  labs(
    title = "Reproductive status",
    color = "Reproductive Status"
  )

print(p_repro)


################################################################
# 2. PCoA BY HARVEST STATUS
#    Pre- vs post-harvest lactating females only
################################################################

# Use the same harvest subset as the harvest statistical analysis
# defined later in this script.
ps_pcoa_harvest <- harvest_subset

# Confirm that the subset contains lactating females only
cat("\nPCoA harvest reproductive status:\n")
print(table(sample_data(ps_pcoa_harvest)$reproductive_status))

cat("\nPCoA harvest sample sizes:\n")
print(table(sample_data(ps_pcoa_harvest)$harvest_status))

# Remove unused taxa
ps_pcoa_harvest <- prune_taxa(
  taxa_sums(ps_pcoa_harvest) > 0,
  ps_pcoa_harvest
)

# Bray-Curtis PCoA
pcoa_harvest <- ordinate(
  ps_pcoa_harvest,
  method = "MDS",
  distance = "bray"
)

p_harvest <- plot_ordination(
  ps_pcoa_harvest,
  pcoa_harvest,
  type = "samples",
  color = "harvest_status"
) +
  geom_point(size = 4) +
  stat_ellipse(
    aes(
      group = harvest_status,
      colour = harvest_status
    ),
    type = "t",
    level = 0.95,
    linewidth = 0.8,
    na.rm = TRUE
  ) +
  theme_bw() +
  theme(legend.position = "right") +
  scale_color_manual(
    values = c(
      "Pre" = "#4CAF50",
      "Post" = "#7F7F7F"
    ),
    breaks = c("Pre", "Post"),
    labels = c(
      "Pre" = "Pre-harvest",
      "Post" = "Post-harvest"
    ),
    drop = TRUE
  ) +
  labs(
    title = "Harvest status in lactating females",
    color = "Harvest Status"
  )

print(p_harvest)

################################################################
# 3. PATCHWORK: PCoA PLOTS SIDE BY SIDE
################################################################

library(patchwork)

# Combine reproductive and harvest PCoA plots
p_pcoa_combined <- (
  p_repro + 
    p_harvest
) +
  plot_layout(
    ncol = 1,
    guides = "collect"
  ) +
  plot_annotation(
    tag_levels = "A"
  ) &
  theme(
    legend.position = "right",
    plot.tag = element_text(
      face = "bold",
      size = 14
    ),
    plot.title = element_text(
      face = "bold",
      size = 12
    )
  )

# Display combined figure
print(p_pcoa_combined)
################################################################
# PERMANOVAS, PAIRWISE PERMANOVA, PERMDISP AND dbRDA
################################################################

library(phyloseq)
library(vegan)

set.seed(711)


################################################################
# 1. REPRODUCTIVE STATUS
################################################################

# Extract sample metadata
samples_df <- data.frame(sample_data(ps))

# Calculate Bray-Curtis distance matrix
dist.matrix <- as.matrix(
  phyloseq::distance(ps, method = "bray")
)

# Exclude PCR and extraction controls
samples_df_nocontrol <- samples_df[
  !samples_df$reproductive_status %in%
    c("PCR_Control", "Extraction_Control"),
  ,
  drop = FALSE
]

# Subset distance matrix to non-control samples
dist_nocontrol <- dist.matrix[
  rownames(samples_df_nocontrol),
  rownames(samples_df_nocontrol),
  drop = FALSE
]

# Convert to a distance object
dist_nocontrol <- as.dist(dist_nocontrol)

# Match metadata order to the distance matrix
samples_df_nocontrol <- samples_df_nocontrol[
  labels(dist_nocontrol),
  ,
  drop = FALSE
]

# Remove unused factor levels
samples_df_nocontrol$reproductive_status <- droplevels(
  factor(samples_df_nocontrol$reproductive_status)
)

# Check sample counts
cat("\nSamples per reproductive status:\n")
print(table(samples_df_nocontrol$reproductive_status))

stopifnot(
  !anyNA(samples_df_nocontrol$reproductive_status)
)


################################################################
# 1A. PERMANOVA: REPRODUCTIVE STATUS
################################################################

ps.perm <- vegan::adonis2(
  dist_nocontrol ~ reproductive_status,
  data = samples_df_nocontrol,
  permutations = 999
)

cat("\nPERMANOVA: Reproductive status\n")
print(ps.perm)


################################################################
# 1B. PAIRWISE PERMANOVA: REPRODUCTIVE STATUS
################################################################

set.seed(711)

repro_groups <- levels(
  samples_df_nocontrol$reproductive_status
)

repro_pairs <- combn(
  repro_groups,
  2,
  simplify = FALSE
)

# Clear any results left over from a previous run
pairwise_repro <- do.call(
  rbind,
  lapply(repro_pairs, function(pair) {
    
    keep <- samples_df_nocontrol$reproductive_status %in% pair
    
    meta_pair <- droplevels(
      samples_df_nocontrol[keep, , drop = FALSE]
    )
    
    dist_pair_matrix <- as.matrix(dist_nocontrol)[
      keep, keep, drop = FALSE
    ]
    
    dist_pair <- as.dist(dist_pair_matrix)
    
    fit <- vegan::adonis2(
      dist_pair ~ reproductive_status,
      data = meta_pair,
      permutations = 999
    )
    
    data.frame(
      Group1 = pair[1],
      Group2 = pair[2],
      F = fit$F[1],
      R2 = fit$R2[1],
      p_value = fit$`Pr(>F)`[1]
    )
  })
)

# Holm correction for the three pairwise comparisons
pairwise_repro$p_adjusted <- p.adjust(
  pairwise_repro$p_value,
  method = "holm"
)

cat("\nPairwise PERMANOVA: Reproductive status\n")
print(pairwise_repro)

################################################################
# 1B(ii). SUBSET PERMANOVA: LACTATING FEMALES VS MALES
################################################################

# Exclude pregnant females and retain only lactating females and males
repro_subset_groups <- c("Female_Lactating", "Male")

keep_lactating_male <- samples_df_nocontrol$reproductive_status %in%
  repro_subset_groups

samples_lactating_male <- samples_df_nocontrol[
  keep_lactating_male,
  ,
  drop = FALSE
]

# Retain the intended group order
samples_lactating_male$reproductive_status <- factor(
  samples_lactating_male$reproductive_status,
  levels = repro_subset_groups
)

# Subset the original Bray-Curtis distance matrix using sample IDs
sample_ids_lactating_male <- rownames(samples_lactating_male)

dist_lactating_male <- as.dist(
  as.matrix(dist_nocontrol)[
    sample_ids_lactating_male,
    sample_ids_lactating_male,
    drop = FALSE
  ]
)

# Ensure metadata and distance matrix are aligned
samples_lactating_male <- samples_lactating_male[
  labels(dist_lactating_male),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(samples_lactating_male),
    labels(dist_lactating_male)
  ),
  !anyNA(samples_lactating_male$reproductive_status)
)

# Check sample sizes
cat("\nSamples in lactating-female vs male subset:\n")
print(table(samples_lactating_male$reproductive_status))


################################################################
# SUBSET PERMANOVA
################################################################

set.seed(711)

permanova_lactating_male <- vegan::adonis2(
  dist_lactating_male ~ reproductive_status,
  data = samples_lactating_male,
  permutations = 9999
)

cat("\nPERMANOVA: Lactating females vs males\n")
print(permanova_lactating_male)


################################################################
# SUBSET PERMDISP
################################################################

# Test homogeneity of multivariate dispersion between these groups
bd_lactating_male <- vegan::betadisper(
  dist_lactating_male,
  group = samples_lactating_male$reproductive_status
)

set.seed(711)

permdisp_lactating_male <- vegan::permutest(
  bd_lactating_male,
  permutations = 9999
)

cat("\nPERMDISP: Lactating females vs males\n")
print(permdisp_lactating_male)


################################################################
# MEAN DISTANCE TO CENTROID BY GROUP
################################################################

cat("\nMean distance to centroid: Lactating females vs males\n")

mean_dispersion_lactating_male <- aggregate(
  bd_lactating_male$distances,
  by = list(
    Group = samples_lactating_male$reproductive_status
  ),
  FUN = mean
)

names(mean_dispersion_lactating_male)[2] <- "Mean_Distance_to_Centroid"

print(mean_dispersion_lactating_male)

################################################################
# 1C. PERMDISP: REPRODUCTIVE STATUS
################################################################

# Test homogeneity of multivariate dispersion
bd <- vegan::betadisper(
  dist_nocontrol,
  samples_df_nocontrol$reproductive_status
)

# Set group order for plotting
repro_plot_levels <- c(
  "Female_Lactating",
  "Female_Pregnant",
  "Male"
)

bd$group <- factor(
  bd$group,
  levels = repro_plot_levels
)

# Custom colours
mycol_repro <- c(
  "Female_Lactating" = "#E69F00",
  "Female_Pregnant" = "#0072B2",
  "Male" = "#D55E00"
)

# Boxplot of distances to group centroids
boxplot(
  bd,
  col = mycol_repro[levels(bd$group)],
  names = c(
    "Female (Lactating)",
    "Female (Pregnant)",
    "Male"
  ),
  xlab = "Reproductive Status",
  ylab = "Distance to Centroid"
)

# Overall and pairwise dispersion tests
cat("\nPERMDISP: Reproductive status\n")

disp_repro <- permutest(
  bd,
  permutations = 999,
  pairwise = TRUE
)

print(disp_repro)


################################################################
# 1C(ii). REPRODUCTIVE SENSITIVITY ANALYSES
# Sørensen presence/absence and fourth-root Bray-Curtis
################################################################

# Uses the same source object and biological samples as the
# primary reproductive PERMANOVA: ps and samples_df_nocontrol.

set.seed(711)

# Reconstruct the reproductive subset using primary-analysis IDs
ps_repro_sensitivity <- prune_samples(
  rownames(samples_df_nocontrol),
  ps
)

ps_repro_sensitivity <- prune_taxa(
  taxa_sums(ps_repro_sensitivity) > 0,
  ps_repro_sensitivity
)

# Validate sample alignment
stopifnot(
  setequal(
    sample_names(ps_repro_sensitivity),
    rownames(samples_df_nocontrol)
  )
)

# Match metadata to phyloseq sample order
meta_repro_sensitivity <- data.frame(
  sample_data(ps_repro_sensitivity)
)

meta_repro_sensitivity <- meta_repro_sensitivity[
  sample_names(ps_repro_sensitivity),
  ,
  drop = FALSE
]

# Confirm biological groups
cat("\nSensitivity-analysis sample sizes:\n")
print(table(meta_repro_sensitivity$reproductive_status))

stopifnot(
  !anyNA(meta_repro_sensitivity$reproductive_status)
)


################################################################
# A. PRESENCE/ABSENCE: SORENSEN DISSIMILARITY
################################################################

# Extract abundance matrix
otu_mat <- as(
  otu_table(ps_repro_sensitivity),
  "matrix"
)

# Orient matrix as samples x taxa
if (taxa_are_rows(ps_repro_sensitivity)) {
  otu_mat <- t(otu_mat)
}

# Convert abundances to binary presence/absence
# while preserving sample and taxon names
otu_pa <- 1L * (otu_mat > 0)

stopifnot(
  identical(
    rownames(otu_pa),
    sample_names(ps_repro_sensitivity)
  ),
  identical(
    colnames(otu_pa),
    taxa_names(ps_repro_sensitivity)
  )
)

# Remove taxa absent from every sample
otu_pa <- otu_pa[
  ,
  colSums(otu_pa) > 0,
  drop = FALSE
]

# Retain taxonomy for the remaining taxa
taxa_pa <- colnames(otu_pa)

tax_pa <- tax_table(ps_repro_sensitivity)[
  taxa_pa,
  ,
  drop = FALSE
]

# Reconstruct valid binary phyloseq object
ps_repro_pa <- phyloseq(
  otu_table(
    t(otu_pa),
    taxa_are_rows = TRUE
  ),
  tax_table(tax_pa),
  sample_data(ps_repro_sensitivity)
)

stopifnot(validObject(ps_repro_pa))

# Binary Bray-Curtis is equivalent to Sørensen dissimilarity
dist_sorensen <- phyloseq::distance(
  ps_repro_pa,
  method = "bray",
  binary = TRUE
)

# Align metadata to distance matrix
meta_sorensen <- meta_repro_sensitivity[
  labels(dist_sorensen),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(meta_sorensen),
    labels(dist_sorensen)
  )
)

# Sørensen PERMANOVA
set.seed(711)

permanova_sorensen <- vegan::adonis2(
  dist_sorensen ~ reproductive_status,
  data = meta_sorensen,
  permutations = 999
)

cat("\nSENSITIVITY: SORENSEN PERMANOVA\n")
print(permanova_sorensen)

# Sørensen PERMDISP
bd_sorensen <- vegan::betadisper(
  dist_sorensen,
  group = meta_sorensen$reproductive_status,
  type = "median",
  bias.adjust = TRUE
)

set.seed(711)

permdisp_sorensen <- vegan::permutest(
  bd_sorensen,
  permutations = 999,
  pairwise = TRUE
)

cat("\nSENSITIVITY: SORENSEN PERMDISP\n")
print(permdisp_sorensen)


################################################################
# B. FOURTH-ROOT-TRANSFORMED BRAY-CURTIS
################################################################

# Down-weight dominant taxa using fourth-root transformation
ps_repro_fourth <- transform_sample_counts(
  ps_repro_sensitivity,
  function(x) x^(1/4)
)

# Calculate Bray-Curtis dissimilarities
dist_fourth <- phyloseq::distance(
  ps_repro_fourth,
  method = "bray"
)

# Align metadata to distance matrix
meta_fourth <- meta_repro_sensitivity[
  labels(dist_fourth),
  ,
  drop = FALSE
]

stopifnot(
  identical(
    rownames(meta_fourth),
    labels(dist_fourth)
  )
)

# Fourth-root PERMANOVA
set.seed(711)

permanova_fourth <- vegan::adonis2(
  dist_fourth ~ reproductive_status,
  data = meta_fourth,
  permutations = 999
)

cat("\nSENSITIVITY: FOURTH-ROOT PERMANOVA\n")
print(permanova_fourth)

# Fourth-root PERMDISP
bd_fourth <- vegan::betadisper(
  dist_fourth,
  group = meta_fourth$reproductive_status,
  type = "median",
  bias.adjust = TRUE
)

set.seed(711)

permdisp_fourth <- vegan::permutest(
  bd_fourth,
  permutations = 999,
  pairwise = TRUE
)

cat("\nSENSITIVITY: FOURTH-ROOT PERMDISP\n")
print(permdisp_fourth)


################################################################
# C. ORIGINAL BRAY-CURTIS: TUKEY PAIRWISE DISPERSION
################################################################

# Uses bd from Section 1C (original Bray-Curtis PERMDISP)
stopifnot(inherits(bd, "betadisper"))

cat("\nORIGINAL BRAY-CURTIS: TUKEY PAIRWISE DISPERSION\n")
print(TukeyHSD(bd))

################################################################
# 1D. dbRDA: REPRODUCTIVE STATUS
################################################################

# Reproductive status as the explanatory variable
db_repro <- vegan::capscale(
  dist_nocontrol ~ reproductive_status,
  data = samples_df_nocontrol
)

# Overall constrained-model test
cat("\ndbRDA overall model test: Reproductive status\n")

db_repro_overall <- anova(
  db_repro,
  permutations = 999
)

print(db_repro_overall)

# Marginal test of the explanatory variable
# With one predictor, this tests the same effect as the overall test
cat("\ndbRDA marginal test: Reproductive status\n")

db_repro_test <- anova(
  db_repro,
  by = "margin",
  permutations = 999
)

print(db_repro_test)

# Model summary
cat("\ndbRDA model summary: Reproductive status\n")
print(summary(db_repro))

# R-squared and adjusted R-squared
cat("\ndbRDA R-squared: Reproductive status\n")
print(vegan::RsquareAdj(db_repro))


################################################################
# 2. HARVEST STATUS
# Pre vs Post harvest in lactating females ONLY
################################################################

# Use the existing subset containing lactating females only
ps_harvest <- harvest_subset

# Confirm reproductive status and harvest groups
cat("\nReproductive status in harvest analysis:\n")
print(table(sample_data(ps_harvest)$reproductive_status))

cat("\nSamples per harvest status:\n")
print(
  table(
    sample_data(ps_harvest)$harvest_status,
    useNA = "ifany"
  )
)

# Extract metadata
samples_harvest <- data.frame(sample_data(ps_harvest))

# Calculate Bray-Curtis distances for this subset
dist_harvest <- phyloseq::distance(
  ps_harvest,
  method = "bray"
)

# Match metadata order to the distance matrix
samples_harvest <- samples_harvest[
  labels(dist_harvest),
  ,
  drop = FALSE
]

# Set harvest status factor order
samples_harvest$harvest_status <- factor(
  samples_harvest$harvest_status,
  levels = c("Pre", "Post")
)

# Validate the analysis subset
stopifnot(
  all(samples_harvest$reproductive_status == "Female_Lactating")
)

stopifnot(
  !anyNA(samples_harvest$harvest_status)
)

stopifnot(
  all(c("Pre", "Post") %in%
        as.character(samples_harvest$harvest_status))
)

# Confirm final sample counts
cat("\nFinal harvest sample counts:\n")
print(table(samples_harvest$harvest_status))

cat(
  "\nTotal samples included:",
  nrow(samples_harvest),
  "\n"
)


################################################################
# 2A. PERMANOVA: HARVEST STATUS
################################################################

ps.perm2 <- vegan::adonis2(
  dist_harvest ~ harvest_status,
  data = samples_harvest,
  permutations = 999
)

cat("\nPERMANOVA: Pre vs Post harvest in lactating females\n")
print(ps.perm2)


################################################################
# 2B. PERMDISP: HARVEST STATUS
################################################################

bd2 <- vegan::betadisper(
  dist_harvest,
  samples_harvest$harvest_status
)

# Boxplot of distances to group centroids
mycol_harvest <- c(
  "Pre" = "#4CAF50",
  "Post" = "saddlebrown"
)

boxplot(
  bd2,
  col = mycol_harvest[levels(bd2$group)],
  names = c("Pre-harvest", "Post-harvest"),
  xlab = "Harvest Status",
  ylab = "Distance to Centroid",
  main = "Lactating Females"
)

# Overall and pairwise dispersion tests
cat("\nPERMDISP: Pre vs Post harvest in lactating females\n")

disp_harvest <- permutest(
  bd2,
  permutations = 999,
  pairwise = TRUE
)

print(disp_harvest)


################################################################
# 2C. dbRDA: HARVEST STATUS IN LACTATING FEMALES
################################################################

# Harvest status as the explanatory variable
db_harvest <- vegan::capscale(
  dist_harvest ~ harvest_status,
  data = samples_harvest
)

# Overall constrained-model test
cat("\ndbRDA overall model test: Harvest status\n")

db_harvest_overall <- anova(
  db_harvest,
  permutations = 999
)

print(db_harvest_overall)

# Marginal test of the explanatory variable
cat("\ndbRDA marginal test: Harvest status\n")

db_harvest_test <- anova(
  db_harvest,
  by = "margin",
  permutations = 999
)

print(db_harvest_test)

# Model summary
cat("\ndbRDA model summary: Harvest status\n")
print(summary(db_harvest))

# R-squared and adjusted R-squared
cat("\ndbRDA R-squared: Harvest status\n")
print(vegan::RsquareAdj(db_harvest))

########################################################
#### TAXONOMIC COMPOSITION OF BAT PREY
#### Before CLAM tests
#### Class and Order relative abundance
########################################################

library(phyloseq)
library(dplyr)
library(tibble)
library(tidyr)

########################################################
#### 1. FUNCTION TO CALCULATE TAXONOMIC COMPOSITION
########################################################

calculate_taxonomic_composition <- function(ps_obj, group_name) {
  
  # Sum reads across all samples in this group
  counts <- taxa_sums(ps_obj)
  
  # Combine abundance and taxonomy
  tax_df <- as.data.frame(tax_table(ps_obj)) %>%
    rownames_to_column("ASV") %>%
    mutate(
      TotalCount = as.numeric(counts[ASV])
    )
  
  # Calculate relative abundance for each taxonomic rank
  calculate_rank <- function(rank_name) {
    
    tax_df %>%
      filter(
        !is.na(.data[[rank_name]]),
        .data[[rank_name]] != ""
      ) %>%
      group_by(Taxon = .data[[rank_name]]) %>%
      summarise(
        TotalCount = sum(TotalCount),
        .groups = "drop"
      ) %>%
      mutate(
        Percentage = TotalCount / sum(TotalCount) * 100,
        Group = group_name,
        TaxonomicLevel = rank_name
      ) %>%
      select(
        Group,
        TaxonomicLevel,
        Taxon,
        TotalCount,
        Percentage
      ) %>%
      arrange(desc(Percentage))
  }
  
  list(
    Class = calculate_rank("Class"),
    Order = calculate_rank("Order")
  )
}


########################################################
#### 2. CREATE GROUP SUBSETS
########################################################

# Female lactating
ps_female_lact <- subset_samples(
  ps,
  reproductive_status == "Female_Lactating"
)

# Female pregnant
ps_female_preg <- subset_samples(
  ps,
  reproductive_status == "Female_Pregnant"
)

# Male
ps_male <- subset_samples(
  ps,
  reproductive_status == "Male"
)

# Pre-harvest
ps_pre <- subset_samples(
  ps,
  harvest_status == "Pre"
)

# Post-harvest
ps_post <- subset_samples(
  ps,
  harvest_status == "Post"
)


########################################################
#### 3. REMOVE TAXA WITH ZERO ABUNDANCE
########################################################

ps_female_lact <- prune_taxa(
  taxa_sums(ps_female_lact) > 0, ps_female_lact
)

ps_female_preg <- prune_taxa(
  taxa_sums(ps_female_preg) > 0, ps_female_preg
)

ps_male <- prune_taxa(
  taxa_sums(ps_male) > 0, ps_male
)

ps_pre <- prune_taxa(
  taxa_sums(ps_pre) > 0, ps_pre
)

ps_post <- prune_taxa(
  taxa_sums(ps_post) > 0, ps_post
)


########################################################
#### 4. CALCULATE CLASS AND ORDER COMPOSITION
########################################################

comp_lact <- calculate_taxonomic_composition(
  ps_female_lact, "Female_Lactating"
)

comp_preg <- calculate_taxonomic_composition(
  ps_female_preg, "Female_Pregnant"
)

comp_male <- calculate_taxonomic_composition(
  ps_male, "Male"
)

comp_pre <- calculate_taxonomic_composition(
  ps_pre, "Pre-harvest"
)

comp_post <- calculate_taxonomic_composition(
  ps_post, "Post-harvest"
)


########################################################
#### 5. COMBINE RESULTS FOR ALL GROUPS
########################################################

# Class-level results
class_summary <- bind_rows(
  comp_lact$Class,
  comp_preg$Class,
  comp_male$Class,
  comp_pre$Class,
  comp_post$Class
) %>%
  mutate(Percentage = round(Percentage, 2))

# Order-level results
order_summary <- bind_rows(
  comp_lact$Order,
  comp_preg$Order,
  comp_male$Order,
  comp_pre$Order,
  comp_post$Order
) %>%
  mutate(Percentage = round(Percentage, 2))


########################################################
#### 6. VIEW RESULTS
########################################################

# All classes across the five groups
print(class_summary, n = Inf)

# All orders across the five groups
print(order_summary, n = Inf)


########################################################
#### 7. CREATE TABLES WITH GROUPS AS COLUMNS
########################################################

# Class table
class_table <- class_summary %>%
  select(Taxon, Group, Percentage) %>%
  pivot_wider(
    names_from = Group,
    values_from = Percentage,
    values_fill = 0
  ) %>%
  arrange(Taxon)

# Order table
order_table <- order_summary %>%
  select(Taxon, Group, Percentage) %>%
  pivot_wider(
    names_from = Group,
    values_from = Percentage,
    values_fill = 0
  ) %>%
  arrange(Taxon)

# Print full tables
print(class_table, n = Inf)
print(order_table, n = Inf)


########################################################
#### 8. EXPORT CSV FILES
########################################################

write.csv(
  class_summary,
  "taxonomic_class_composition_all_groups.csv",
  row.names = FALSE
)

write.csv(
  order_summary,
  "taxonomic_order_composition_all_groups.csv",
  row.names = FALSE
)

write.csv(
  class_table,
  "taxonomic_class_composition_comparison.csv",
  row.names = FALSE
)

write.csv(
  order_table,
  "taxonomic_order_composition_comparison.csv",
  row.names = FALSE
)
#############################################
#### CLAM TESTS -- NORMALISED
#### 1. Reproductive status: Pregnant vs Lactating
#### 2. Harvest status: Pre vs Post in Lactating Females Only
#############################################

library(phyloseq)
library(MiscMetabar)
library(ggplot2)
library(dplyr)
library(tibble)
library(scales)

#############################################
# 1. REPRODUCTIVE STATUS
# Pregnant vs Lactating females ONLY
#############################################

# Subset to the two reproductive groups
repro_subset <- subset_samples(
  ps,
  reproductive_status %in% c("Female_Pregnant", "Female_Lactating")
)

repro_subset <- prune_samples(
  sample_sums(repro_subset) > 0,
  repro_subset
)

repro_subset <- prune_taxa(
  taxa_sums(repro_subset) > 0,
  repro_subset
)

# Confirm sample groups
print(table(sample_data(repro_subset)$reproductive_status))

# Check read depths before rarefaction
summary(sample_sums(repro_subset))

# Rarefy to 1000 reads per sample
repro_rare <- rarefy_even_depth(
  repro_subset,
  sample.size = 1000,
  rngseed = 7,
  replace = FALSE,
  trimOTUs = TRUE,
  verbose = TRUE
)

# Confirm groups after rarefaction
print(table(sample_data(repro_rare)$reproductive_status))

# CLAM test: Pregnant vs Lactating
repro_clam <- clamtest(
  t(otu_table(repro_rare)),
  sample_data(repro_rare)$reproductive_status,
  alpha = 0.01,
  specialization = 2/3
)

# Inspect classification labels returned by CLAM
print(table(repro_clam$Classes))
plot(repro_clam)
summary(repro_clam)

# Separate CLAM classifications
repro_generalist <- repro_clam[
  repro_clam$Classes == "Generalist", ]

repro_too_rare <- repro_clam[
  repro_clam$Classes == "Too_rare", ]

# Inspect specialist labels before extracting them
repro_specialist_labels <- unique(
  repro_clam$Classes[
    grepl("Specialist", repro_clam$Classes)
  ]
)

print(repro_specialist_labels)

# Identify specialist taxa for each reproductive group
# Use the exact labels printed above.
# Replace the label strings below if your output differs.

repro_specialist_pregnant <- repro_clam[
  repro_clam$Classes == "Specialist_Female_Pregnant", ]

repro_specialist_lactating <- repro_clam[
  repro_clam$Classes == "Specialist_Female_Lactating", ]

# Extract taxonomy and export specialist ASVs
repro_tax_table <- as.data.frame(tax_table(repro_subset))

ASV_pregnant <- repro_specialist_pregnant$Species
tax_pregnant <- repro_tax_table[
  rownames(repro_tax_table) %in% ASV_pregnant,
  ,
  drop = FALSE
]

write.csv(
  tax_pregnant,
  "specialist_female_pregnant_species.csv",
  row.names = TRUE
)

ASV_lactating <- repro_specialist_lactating$Species
tax_lactating <- repro_tax_table[
  rownames(repro_tax_table) %in% ASV_lactating,
  ,
  drop = FALSE
]

write.csv(
  tax_lactating,
  "specialist_female_lactating_species.csv",
  row.names = TRUE
)

head(tax_pregnant)
head(tax_lactating)


#############################################
# 2. HARVEST STATUS
# Pre vs Post in lactating females ONLY
#############################################

# Use the previously defined lactating-female harvest subset
# harvest_subset should contain Female_Lactating samples only.

print(table(sample_data(harvest_subset)$reproductive_status))
print(table(sample_data(harvest_subset)$harvest_status))

# Confirm only lactating females and the expected harvest groups
stopifnot(
  all(sample_data(harvest_subset)$reproductive_status ==
        "Female_Lactating")
)

stopifnot(
  all(c("Pre", "Post") %in%
        as.character(sample_data(harvest_subset)$harvest_status))
)

# Check read depths before rarefaction
summary(sample_sums(harvest_subset))

# Rarefy to 1000 reads per sample
harvest_rare <- rarefy_even_depth(
  harvest_subset,
  sample.size = 1000,
  rngseed = 7,
  replace = FALSE,
  trimOTUs = TRUE,
  verbose = TRUE
)

# Confirm groups after rarefaction
print(table(sample_data(harvest_rare)$reproductive_status))
print(table(sample_data(harvest_rare)$harvest_status))

# CLAM test: Pre vs Post harvest
harvest_clam <- clamtest(
  t(otu_table(harvest_rare)),
  sample_data(harvest_rare)$harvest_status,
  alpha = 0.01,
  specialization = 2/3
)

# Inspect classifications
print(table(harvest_clam$Classes))
plot(harvest_clam)
summary(harvest_clam)

# Separate CLAM classifications
harvest_generalist <- harvest_clam[
  harvest_clam$Classes == "Generalist", ]

harvest_too_rare <- harvest_clam[
  harvest_clam$Classes == "Too_rare", ]

# Inspect specialist labels returned by CLAM
harvest_specialist_labels <- unique(
  harvest_clam$Classes[
    grepl("Specialist", harvest_clam$Classes)
  ]
)

print(harvest_specialist_labels)

# Extract Pre and Post specialist taxa
# Confirm the labels above match these strings.

harvest_specialist_pre <- harvest_clam[
  harvest_clam$Classes == "Specialist_Pre", ]

harvest_specialist_post <- harvest_clam[
  harvest_clam$Classes == "Specialist_Post", ]

# Extract taxonomy
harvest_tax_table <- as.data.frame(
  tax_table(harvest_subset)
)

ASV_pre <- harvest_specialist_pre$Species
tax_pre <- harvest_tax_table[
  rownames(harvest_tax_table) %in% ASV_pre,
  ,
  drop = FALSE
]

write.csv(
  tax_pre,
  "specialist_pre_harvest_species.csv",
  row.names = TRUE
)

ASV_post <- harvest_specialist_post$Species
tax_post <- harvest_tax_table[
  rownames(harvest_tax_table) %in% ASV_post,
  ,
  drop = FALSE
]

write.csv(
  tax_post,
  "specialist_post_harvest_species.csv",
  row.names = TRUE
)

head(tax_pre)
head(tax_post)

### HAVE TO CHECK XLXS MANUALLY PRIOR TO THIS STEP
#############################################
# 3. BIOSTATUS PIE CHARTS
# Pregnant, Lactating, Pre, Post specialists
#############################################

plot_biostatus_pie <- function(filename, title) {
  
  data <- read.csv(filename, stringsAsFactors = FALSE)
  
  if (!"Biostatus" %in% names(data)) {
    stop(paste("'Biostatus' column not found in", filename))
  }
  
  biostatus_df <- data %>%
    filter(!is.na(Biostatus), Biostatus != "") %>%
    count(Biostatus) %>%
    mutate(
      Percentage = n / sum(n) * 100,
      Label = paste0(
        Biostatus, " (", round(Percentage, 1), "%)"
      )
    )
  
  ggplot(biostatus_df, aes(x = "", y = n, fill = Label)) +
    geom_col(width = 1) +
    coord_polar("y") +
    theme_void() +
    labs(title = title, fill = "Biostatus")
}

# Run after confirming these CSV files exist and contain Biostatus
plot_biostatus_pie(
  "Specialist Pregnant.csv",
  "Biostatus of Pregnant-Female Specialist Taxa"
)

plot_biostatus_pie(
  "Specialist Lactating.csv",
  "Biostatus of Lactating-Female Specialist Taxa"
)

plot_biostatus_pie(
  "Specialist Pre.csv",
  "Biostatus of Pre-harvest Specialist Taxa"
)

plot_biostatus_pie(
  "Specialist Post.csv",
  "Biostatus of Post-harvest Specialist Taxa"
)


#############################################
# 4. ORDER PIE CHARTS
# Pregnant, Lactating, Pre, Post specialists
#############################################

plot_order_pie <- function(filename, title) {
  
  data <- read.csv(filename, stringsAsFactors = FALSE)
  
  if (!"Order" %in% names(data)) {
    stop(paste("'Order' column not found in", filename))
  }
  
  order_counts <- data %>%
    filter(!is.na(Order), Order != "") %>%
    count(Order) %>%
    mutate(
      Percent = n / sum(n) * 100,
      Label = paste0(
        Order, " (", round(Percent, 1), "%)"
      )
    )
  
  ggplot(order_counts, aes(x = "", y = n, fill = Label)) +
    geom_col(width = 1) +
    coord_polar(theta = "y") +
    theme_void() +
    ggtitle(title) +
    theme(plot.title = element_text(hjust = 0.5)) +
    scale_fill_brewer(palette = "Set3", name = "Order")
}

plot_order_pie(
  "Specialist Pregnant.csv",
  "Orders of Pregnant-Female Specialist Taxa"
)

plot_order_pie(
  "Specialist Lactating.csv",
  "Orders of Lactating-Female Specialist Taxa"
)

plot_order_pie(
  "Specialist Pre.csv",
  "Orders of Pre-harvest Specialist Taxa"
)

plot_order_pie(
  "Specialist Post.csv",
  "Orders of Post-harvest Specialist Taxa"
)


#############################################
# 5. CLASS AND ORDER PROPORTIONS
# Reproductive comparison: Pregnant vs Lactating
# Harvest comparison: Pre vs Post, lactating females only
#############################################

# Function to plot taxonomic proportions
plot_tax_pie <- function(ps_obj, tax_rank, plot_title) {
  
  tax_df <- as.data.frame(tax_table(ps_obj))
  counts <- taxa_sums(ps_obj)
  
  df <- tax_df %>%
    rownames_to_column("ASV") %>%
    mutate(Count = counts[ASV]) %>%
    filter(!is.na(.data[[tax_rank]])) %>%
    group_by(.data[[tax_rank]]) %>%
    summarise(TotalCount = sum(Count), .groups = "drop") %>%
    mutate(
      Proportion = TotalCount / sum(TotalCount),
      Label = paste0(
        .data[[tax_rank]], " (",
        percent(Proportion, accuracy = 0.1), ")"
      )
    )
  
  df[[tax_rank]] <- factor(
    df[[tax_rank]],
    levels = df[[tax_rank]][order(df$Proportion, decreasing = TRUE)]
  )
  
  df$Label <- factor(
    df$Label,
    levels = df$Label[order(df$Proportion, decreasing = TRUE)]
  )
  
  ggplot(df, aes(x = "", y = Proportion, fill = Label)) +
    geom_col(width = 1, color = "white") +
    coord_polar(theta = "y") +
    labs(title = plot_title, fill = tax_rank) +
    theme_void() +
    theme(
      legend.position = "right",
      plot.title = element_text(hjust = 0.5)
    )
}


# Harvest subsets: restrict BOTH to lactating females
ps_pre_lact <- subset_samples(
  harvest_subset,
  harvest_status == "Pre"
)

ps_pre_lact <- prune_taxa(
  taxa_sums(ps_pre_lact) > 0,
  ps_pre_lact
)

ps_post_lact <- subset_samples(
  harvest_subset,
  harvest_status == "Post"
)

ps_post_lact <- prune_taxa(
  taxa_sums(ps_post_lact) > 0,
  ps_post_lact
)

# Reproductive subsets: pregnant vs lactating females only
ps_female_lact <- subset_samples(
  ps,
  reproductive_status == "Female_Lactating"
)

ps_female_lact <- prune_taxa(
  taxa_sums(ps_female_lact) > 0,
  ps_female_lact
)

ps_female_preg <- subset_samples(
  ps,
  reproductive_status == "Female_Pregnant"
)

ps_female_preg <- prune_taxa(
  taxa_sums(ps_female_preg) > 0,
  ps_female_preg
)


# Function to calculate and print taxonomic proportions
print_tax_table <- function(ps, tax_rank, group_name) {
  
  # Agglomerate taxa at the requested taxonomic rank
  ps_rank <- tax_glom(ps, taxrank = tax_rank, NArm = FALSE)
  
  # Extract abundance table
  abundances <- taxa_sums(ps_rank)
  
  # Extract taxonomy
  taxonomy <- as.data.frame(tax_table(ps_rank))
  
  # Combine taxonomy and abundance
  results <- data.frame(
    Taxon = taxonomy[[tax_rank]],
    Abundance = abundances
  )
  
  # Replace missing taxonomic labels
  results$Taxon[is.na(results$Taxon) | results$Taxon == ""] <- "Unclassified"
  
  # Combine duplicate labels, if any
  results <- aggregate(Abundance ~ Taxon, data = results, sum)
  
  # Calculate percentages
  results$Percentage <- 100 * results$Abundance / sum(results$Abundance)
  
  # Sort from most to least abundant
  results <- results[order(-results$Percentage), ]
  
  # Print table
  cat("\n", group_name, "-", tax_rank, "proportions\n")
  print(results, row.names = FALSE, digits = 4)
  
  return(results)
}

# Class proportions: plots and tables
print(plot_tax_pie(ps_pre_lact, "Class", "Pre-harvest Lactating Females: Class"))
pre_lact_class <- print_tax_table(ps_pre_lact, "Class", "Pre-harvest Lactating Females")

print(plot_tax_pie(ps_post_lact, "Class", "Post-harvest Lactating Females: Class"))
post_lact_class <- print_tax_table(ps_post_lact, "Class", "Post-harvest Lactating Females")

print(plot_tax_pie(ps_female_lact, "Class", "Lactating Females: Class"))
lact_class <- print_tax_table(ps_female_lact, "Class", "Lactating Females")

print(plot_tax_pie(ps_female_preg, "Class", "Pregnant Females: Class"))
preg_class <- print_tax_table(ps_female_preg, "Class", "Pregnant Females")


# Combine Class tables with group-specific headings
pre_lact_class <- pre_lact_class %>%
  rename(
    Pre_harvest_Abundance = Abundance,
    Pre_harvest_Percentage = Percentage
  )

post_lact_class <- post_lact_class %>%
  rename(
    Post_harvest_Abundance = Abundance,
    Post_harvest_Percentage = Percentage
  )

lact_class <- lact_class %>%
  rename(
    Lactating_Abundance = Abundance,
    Lactating_Percentage = Percentage
  )

preg_class <- preg_class %>%
  rename(
    Pregnant_Abundance = Abundance,
    Pregnant_Percentage = Percentage
  )

class_comparison <- Reduce(
  function(x, y) merge(x, y, by = "Taxon", all = TRUE),
  list(pre_lact_class, post_lact_class, lact_class, preg_class)
)

class_comparison <- class_comparison %>%
  mutate(across(-Taxon, ~replace_na(.x, 0)))

print(class_comparison)


# Order proportions: plots and tables
print(plot_tax_pie(ps_pre_lact, "Order", "Pre-harvest Lactating Females: Order"))
pre_lact_order <- print_tax_table(ps_pre_lact, "Order", "Pre-harvest Lactating Females")

print(plot_tax_pie(ps_post_lact, "Order", "Post-harvest Lactating Females: Order"))
post_lact_order <- print_tax_table(ps_post_lact, "Order", "Post-harvest Lactating Females")

print(plot_tax_pie(ps_female_lact, "Order", "Lactating Females: Order"))
lact_order <- print_tax_table(ps_female_lact, "Order", "Lactating Females")

print(plot_tax_pie(ps_female_preg, "Order", "Pregnant Females: Order"))
preg_order <- print_tax_table(ps_female_preg, "Order", "Pregnant Females")

# Combine Order tables with group-specific headings
pre_lact_order <- pre_lact_order %>%
  rename(
    Pre_harvest_Abundance = Abundance,
    Pre_harvest_Percentage = Percentage
  )

post_lact_order <- post_lact_order %>%
  rename(
    Post_harvest_Abundance = Abundance,
    Post_harvest_Percentage = Percentage
  )

lact_order <- lact_order %>%
  rename(
    Lactating_Abundance = Abundance,
    Lactating_Percentage = Percentage
  )

preg_order <- preg_order %>%
  rename(
    Pregnant_Abundance = Abundance,
    Pregnant_Percentage = Percentage
  )

order_comparison <- Reduce(
  function(x, y) merge(x, y, by = "Taxon", all = TRUE),
  list(pre_lact_order, post_lact_order, lact_order, preg_order)
)

order_comparison <- order_comparison %>%
  mutate(across(-Taxon, ~replace_na(.x, 0)))

print(order_comparison)
