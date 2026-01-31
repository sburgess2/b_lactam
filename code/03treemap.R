library(tidyverse)
library(paletteer)
library(ggiraph)
library(showtext)
library(sysfonts)
library(treemapify)
library(treemap)
# devtools::install_github("timelyportfolio/d3treeR")
library(d3treeR)
library(showtext)
library(sysfonts)
library(htmlwidgets)

#############################
# Load fonts using sysfonts##
#############################

font_add_google(name = "Lato", family = "lato")

# enables showtext package to automatically render text
showtext_auto()
showtext_opts(dpi = 300)

font <- "lato"

###############################################################################

######################
## Read and tidy data##
######################

enzymes <- read.csv("data/betalactamase_enzymes.csv")
enzymes_tidy <- enzymes %>%
  mutate(functionalinformation = str_replace_all(functionalinformation, "view", "")) %>%
  mutate(functionalinformation = str_trim(functionalinformation)) %>%
  mutate(functionalinformation = if_else(
    functionalinformation == "", "Unknown", functionalinformation
  )) %>%
  filter(protein_name != "MOX" & protein_name != "ACC" & protein_name != "LAT" &
    protein_name != "ROB" & protein_name != "TLA") %>%
  mutate(functionalinformation = recode(functionalinformation,
    "IR ESBL" = "ESBL",
    "broad spectrum + CAZ" = "ESBL",
    "IR carbapenemase" = "Carbapenemase",
    "ESBL + IRT" = "ESBL",
    "IR broad spectrum" = "Broad spectrum",
    "broad spectrum" = "Broad spectrum",
    "Narrow" = "Narrow spectrum",
    "carbapenemase" = "Carbapenemase",
    "narrow spectrum" = "Narrow spectrum"
  )) %>%
  mutate(functionalinformation = if_else(protein_name %in% c("FOX", "DHA", "CMY"), "AmpC", functionalinformation)) %>%
  mutate(functionalinformation = if_else(protein_name %in% c("NDM", "IMP"), "Carbapenemase", functionalinformation))

tm_data <- enzymes_tidy %>%
  select(functionalinformation, protein_name, protein_variant) %>%
  group_by(functionalinformation, protein_name) %>%
  mutate(n_proteins = n()) %>%
  ungroup() %>%
  group_by(functionalinformation, protein_name, protein_variant) %>%
  mutate(n_variants = n()) %>%
  mutate(
    label_text = paste0(protein_name, " (", n_variants, " variants)")
  ) %>%
  group_by(functionalinformation) %>%
  mutate(n_function = n()) %>%
  mutate(protein_variant = str_extract(protein_variant, "\\d+")) %>%
  mutate(protein_variant = as.numeric(protein_variant)) %>%
  drop_na() %>%
  distinct()

functional_colours <- c(
  "Carbapenemase" = "#66C5CCFF",
  "ESBL" = "#9EB9F3FF",
  "Unknown" = "#B3B3B3FF",
  "Broad spectrum" = "#87C55FFF",
  "AmpC" = "#B497E7FF",
  "IR" = "#FE88B1FF",
  "Narrow spectrum" = "#F6CF71FF"
)

tm_data[!complete.cases(tm_data), ]


tm_data$functionalinformation <- factor(
  tm_data$functionalinformation,
  levels = names(functional_colours)
)

p <- treemap(tm_data,
  index = c("functionalinformation", "protein_name", "protein_variant"),
  vSize = "n_variants",
  type = "index",
  vColor = "functionalinformation",
  fontsize.labels = c(8, 8, 6), # size of labels. Give the size per level of aggregation: size for group, size for subgroup, sub-subgroups...
  fontcolor.labels = c("black", "black", "black"), # Color of labels
  fontface.labels = c(2, 2, 1), # Font of labels: 1,2,3,4 for normal, bold, italic, bold-italic...
  # palette = "Set2",
  palette = functional_colours,
  bg.labels = c("transparent"),
  border.col = "black",
  border.lwds = c(5, 2, 2),
  inflate.labels = F,
  lowerbound.cex.labels = c(0.5),
  title = "Beta-lactamase enzymes and their function",
  position.legend = "none",
  fontfamily.labels = font,
  fontfamily.title = font,
  align.labels = list(
    c("left", "top"),
    c("right", "bottom")
  )
)
