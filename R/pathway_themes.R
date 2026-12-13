# =============================================================================
# pathway_themes.R
#
# Helpers for collapsing MSigDB gene-set names into (a) a coarse structural
# "class" (what KIND of set this is) and, later, (b) a biological theme
# (grouping pathway-like sets that describe the same process).
#
# Consumed by SummarizePathways() and exported as small user-facing helpers so
# a result table from any source can be annotated the same way.
# =============================================================================

# -----------------------------------------------------------------------------
# .nk_msigdb_set_class()
# Vectorized. Maps each gene-set name to one coarse class label.
#
# The huge MSigDB collections (C1/C3/C4/C6/C7/C8, and the non-process arms of
# C5) have no meaningful "biological process" theme - a positional band or a
# "targets of MYC" motif set is a different kind of object. Rather than force
# them into a process vocabulary, we label them by what they are and let the
# summary filter to the pathway-like classes before theming.
#
# `gs_collection` / `gs_subcollection` (the msigdbr columns) are authoritative
# when supplied. Otherwise the class is inferred from the name prefix, which
# reliably resolves Hallmark, the canonical-pathway DBs, GO and HPO; the
# collection-only classes fall back to "Other / unclassified".
# -----------------------------------------------------------------------------
.nk_msigdb_set_class <- function(gs_name,
                                 gs_collection    = NULL,
                                 gs_subcollection = NULL) {

  n <- length(gs_name)
  if (n == 0) return(character(0))
  up  <- toupper(as.character(gs_name))
  col <- if (is.null(gs_collection))    rep(NA_character_, n) else
    toupper(as.character(gs_collection))
  sub <- if (is.null(gs_subcollection)) rep(NA_character_, n) else
    toupper(as.character(gs_subcollection))
  col <- rep_len(col, n)
  sub <- rep_len(sub, n)

  out <- rep(NA_character_, n)

  set_if <- function(mask, label) {
    mask <- mask & is.na(out)
    out[which(mask)] <<- label
  }

  # ---- Collection-authoritative rules (only where the column was supplied) --
  set_if(col == "H",                                     "Hallmark")
  set_if(col == "C1",                                    "Chromosomal Location")
  set_if(col == "C8",                                    "Cell Types")
  set_if(col == "C6",                                    "Oncogenic Signatures")
  set_if(col == "C7",                                    "Immune")
  set_if(col == "C4",                                    "Cancer Modules")
  set_if(col == "C3" & grepl("MIR", sub),                "microRNA Targets")
  set_if(col == "C3",                                    "Transcription Factor Targets")
  set_if(col == "C5" & sub == "GO:BP",                   "GO Biological Process")
  set_if(col == "C5" & sub == "GO:MF",                   "GO Molecular Function")
  set_if(col == "C5" & sub == "GO:CC",                   "GO Cellular Component")
  set_if(col == "C5" & sub == "HPO",                     "Human Phenotype")
  set_if(col == "C5",                                    "Gene Ontology")
  set_if(col == "C2" & sub == "CGP",                     "Perturbation Signatures")
  set_if(col == "C2" & grepl("^CP",  sub),               "Canonical Pathway")
  set_if(col == "C2" & sub == "CP",                      "Canonical Pathway")

  # ---- Name-prefix fallback (no collection column, or collection unmatched) -
  set_if(startsWith(up, "HALLMARK_"),                    "Hallmark")
  set_if(startsWith(up, "GOBP_"),                        "GO Biological Process")
  set_if(startsWith(up, "GOMF_"),                        "GO Molecular Function")
  set_if(startsWith(up, "GOCC_"),                        "GO Cellular Component")
  set_if(startsWith(up, "HP_"),                          "Human Phenotype")
  set_if(startsWith(up, "REACTOME_"),                    "Canonical Pathway")
  set_if(startsWith(up, "KEGG_") | startsWith(up, "KEGGMEDICUS_") |
           startsWith(up, "KEGG_MEDICUS_"),              "Canonical Pathway")
  set_if(startsWith(up, "WP_"),                          "Canonical Pathway")
  set_if(startsWith(up, "BIOCARTA_"),                    "Canonical Pathway")
  set_if(startsWith(up, "PID_"),                         "Canonical Pathway")
  set_if(startsWith(up, "REGULATION_OF") | startsWith(up, "POSITIVE_REGULATION") |
           startsWith(up, "NEGATIVE_REGULATION"),        "GO Biological Process")

  out[is.na(out)] <- "Other / unclassified"
  out
}

# Classes that carry a real biological process and are worth grouping into
# themes. Everything else is reported by class only.
.nk_themeable_classes <- c("Hallmark", "Canonical Pathway", "GO Biological Process")


#' Classify MSigDB gene-set names by kind
#'
#' @description
#' Collapses gene-set names into a small set of structural classes - e.g.
#' \code{"Hallmark"}, \code{"Canonical Pathway"}, \code{"GO Biological
#' Process"}, \code{"Immune"}, \code{"Transcription Factor Targets"},
#' \code{"Chromosomal Location"}. Useful for triaging a large enrichment
#' result before looking at biology: the pathway-like classes (Hallmark,
#' canonical pathways, GO:BP) are the ones worth grouping into themes; the rest
#' (positional bands, motif-target sets, perturbation signatures) are a
#' different kind of object and are better reported by class alone.
#'
#' @param gs_name Character vector of MSigDB gene-set names (e.g.
#'   \code{"HALLMARK_HYPOXIA"}, \code{"GOBP_INFLAMMATORY_RESPONSE"}).
#' @param gs_collection,gs_subcollection Optional character vectors of the
#'   MSigDB collection / sub-collection for each set (the \pkg{msigdbr}
#'   \code{gs_collection} / \code{gs_subcollection} columns). When supplied
#'   they are used authoritatively; otherwise the class is inferred from the
#'   name prefix, which resolves Hallmark, the canonical-pathway databases, GO
#'   and HPO reliably and labels the rest \code{"Other / unclassified"}.
#'
#' @return A character vector the same length as \code{gs_name}.
#' @export
#'
#' @examples
#' MsigdbSetClass(c("HALLMARK_HYPOXIA", "GOBP_AUTOPHAGY", "REACTOME_MITOSIS",
#'                  "CHR17Q21", "MIR21_TARGETS"))
MsigdbSetClass <- function(gs_name, gs_collection = NULL, gs_subcollection = NULL) {
  .nk_msigdb_set_class(gs_name, gs_collection, gs_subcollection)
}


# ---------------------------------------------------------------------------
# .nk_pathway_theme_rules()
# Ordered (theme, keyword) rules for grouping pathway-like gene sets by the
# biology in their NAME. First match wins, so more specific programs come
# before broad ones. Keywords are UPPERCASE substrings tested against the set
# name with underscores kept (so "TCA_CYCLE" and "MYC_TARGETS" work).
#
# Adapted and extended from a hand-built rule set used on SEA-AD microglia
# GSEA output; tuned for Hallmark / Reactome / KEGG / WikiPathways / GO:BP
# naming. Deterministic, offline, no gene-level input - the alternative
# leading-edge clustering is too sparse to group a large, mixed result.
# ---------------------------------------------------------------------------
.nk_pathway_theme_rules <- function() {
  list(
    "Translation & ribosome" = c(
      "RIBOSOM", "TRANSLATION", "RRNA", "NONSENSE_MEDIATED", "SRP_DEPENDENT",
      "_EIF", "EUKARYOTIC_TRANSLATION", "TRNA", "SELENOAMINO", "PEPTIDE_CHAIN",
      "VIRAL_MRNA", "CAP_DEPENDENT", "POLYSOME", "AMINOACYL"),
    "Oxidative phosphorylation & mitochondria" = c(
      "OXIDATIVE_PHOSPHORYLATION", "OXPHOS", "RESPIRATORY_ELECTRON",
      "AEROBIC_RESPIRATION", "MITOCHOND", "TCA_CYCLE", "CITRIC_ACID",
      "COMPLEX_I", "ATP_SYNTH", "ELECTRON_TRANSPORT", "CARDIOLIPIN",
      "MITOPHAGY", "OXPHOS"),
    "Oxidative stress & antioxidant defense" = c(
      "REACTIVE_OXYGEN", "OXIDATIVE_STRESS", "CHEMICAL_STRESS", "GLUTATHIONE",
      "NRF2", "NFE2L2", "KEAP1", "ANTIOXIDANT", "ANTI_OXIDANT", "FERROPTOSIS",
      "DETOXIFICATION", "PEROXIREDOXIN", "SUPEROXIDE"),
    "Hypoxia & HIF signaling" = c("HYPOXIA", "HIF1", "HIF_1", "HIF_TARGET"),
    "Heme & iron metabolism" = c(
      "HEME", "IRON", "FERRITIN", "TRANSFERRIN", "PORPHYRIN", "FERROPTOSIS"),
    "Interferon & antiviral response" = c(
      "INTERFERON", "ANTIVIRAL", "_ISG", "IFN_", "RIG_I", "RIG_LIKE",
      "DDX58", "TYPE_I_INTERFERON", "IRF"),
    "Innate immune & inflammatory signaling" = c(
      "INFLAMMAT", "TNFA", "TNF_", "NFKB", "NF_KAPPA", "IL2_STAT5", "IL6_JAK",
      "INTERLEUKIN", "COMPLEMENT", "CHEMOKINE", "CYTOKINE", "INFLAMMASOME",
      "MICROGLIA", "PHAGOCYT", "NEUTROPHIL", "MACROPHAGE", "INNATE_IMMUNE",
      "TOLL_LIKE", "TLR", "NLRP3", "MYD88", "NEUROINFLAMMATION"),
    "Adaptive immunity & antigen presentation" = c(
      "ANTIGEN_PROCESSING", "ANTIGEN_PRESENTATION", "_MHC", "MHC_CLASS",
      "T_CELL_RECEPTOR", "B_CELL_RECEPTOR", "TCR_", "BCR_", "IMMUNOGLOBULIN",
      "LYMPHOCYTE", "TH1_", "TH2_", "TH17", "COSTIMULAT", "PD_1", "CTLA4"),
    "Infection & host-pathogen" = c(
      "INFECTION", "VIRUS", "VIRAL", "BACTERI", "INFLUENZA", "HERPES", "HIV_",
      "SARS", "COVID", "TUBERCULOSIS", "LEISHMANIA", "TOXOPLASM", "MALARIA",
      "PATHOGENIC_ESCHERICHIA", "EPSTEIN_BARR", "HEPATITIS", "MEASLES"),
    "Proteostasis, autophagy & lysosome" = c(
      "AUTOPHAG", "LYSOSOM", "PROTEASOM", "UBIQUITIN", "UNFOLDED_PROTEIN",
      "ER_STRESS", "CHAPERON", "PROTEIN_FOLDING", "ERAD", "N_GLYCAN",
      "HEAT_SHOCK", "AGGRESOME"),
    "Vesicle transport & secretion" = c(
      "ENDOPLASMIC_RETICULUM", "GOLGI", "MEMBRANE_TRAFFICKING", "VESICLE",
      "ENDOSOM", "ENDOCYTOSIS", "EXOCYTOSIS", "SNARE", "COPI", "COPII",
      "CLATHRIN", "PROTEIN_SECRETION", "SECRETORY"),
    "Lipid & cholesterol metabolism" = c(
      "CHOLESTEROL", "LIPID", "FATTY_ACID", "LIPOPROTEIN", "SPHINGOLIPID",
      "PHOSPHOLIP", "STEROL", "TRIGLYCERID", "_PPAR", "ADIPOGENESIS",
      "BILE_ACID", "STEROID_BIOSYNTHESIS", "KETONE", "GLYCEROLIPID",
      "ARACHIDONIC", "EICOSANOID", "PROSTAGLANDIN"),
    "Core metabolism (carbohydrate & amino acid)" = c(
      "GLYCOLYSIS", "GLUCONEO", "AMINO_ACID", "UREA_CYCLE", "PENTOSE",
      "PURINE", "PYRIMIDINE", "NUCLEOTIDE_METABOLISM", "GLYCOGEN",
      "STARVATION", "METABOLISM_OF_", "GALACTOSE", "FRUCTOSE", "PYRUVATE",
      "ONE_CARBON", "FOLATE", "BIOTIN", "GLUCOSE_METABOLISM", "INSULIN_SECRETION"),
    "Cell cycle, DNA damage & senescence" = c(
      "CELL_CYCLE", "MITOTIC", "DNA_REPAIR", "DNA_DAMAGE", "G2M", "E2F",
      "P53_", "TP53", "SENESCEN", "APOPTO", "TELOMER", "CHECKPOINT",
      "DOUBLE_STRAND", "SPINDLE", "CHROMOSOME_SEGREGATION", "CYCLIN",
      "PROGRAMMED_CELL_DEATH", "NECROPTOSIS", "PYROPTOSIS"),
    "Transcription & chromatin" = c(
      "TRANSCRIPTION", "CHROMATIN", "HISTONE", "RNA_POLYMERASE", "SPLICING",
      "MRNA_PROCESSING", "MRNA_SPLICING", "EPIGENET", "DNA_METHYLATION",
      "NUCLEAR_RECEPTOR", "MYC_TARGETS", "POLYCOMB", "SUMOYLATION"),
    "Growth factor & RTK signaling" = c(
      "RECEPTOR_TYROSINE", "FGFR", "EGFR", "_EGF_", "PDGF", "VEGF", "MAPK",
      "_ERK", "PI3K", "_AKT", "RAS_", "_MTOR", "MTORC", "INSULIN_SIGNAL",
      "IGF1", "_IGF_", "_WNT", "NOTCH", "HEDGEHOG", "TGF_BETA", "SMAD",
      "JAK_STAT", "STAT3", "STAT5", "GPCR", "G_PROTEIN", "CALCIUM_SIGNALING",
      "SECOND_MESSENGER", "CAMP", "RAP1", "RHO_GTPASE_CYCLE"),
    "Synaptic & neuronal signaling" = c(
      "NEURONAL_SYSTEM", "SYNAP", "NEUROTRANSMITTER", "GLUTAMATE_RECEPTOR",
      "GABA", "AXON", "POTASSIUM_CHANNEL", "SODIUM_CHANNEL", "VOLTAGE_GATED",
      "NMDA", "DOPAMIN", "SEROTON", "ACETYLCHOLIN", "NEUROTRANSMISSION",
      "LONG_TERM_POTENTIATION", "NEURITE", "DENDRITE", "NEUROTROPHIN", "NGF_"),
    "Neurodegeneration disease modules" = c(
      "ALZHEIMER", "PARKINSON", "HUNTINGTON", "AMYOTROPHIC", "PRION",
      "NEURODEGENERAT", "TAU_", "AMYLOID", "LEWY", "FRONTOTEMPORAL",
      "MICROTUBULE_ASSOCIATED_PROTEIN_TAU"),
    "Extracellular matrix & adhesion" = c(
      "EXTRACELLULAR_MATRIX", "_ECM", "COLLAGEN", "INTEGRIN", "CELL_ADHESION",
      "FOCAL_ADHESION", "LAMININ", "_EMT", "EPITHELIAL_MESENCHYMAL",
      "CADHERIN", "TIGHT_JUNCTION", "ADHERENS", "GAP_JUNCTION",
      "MATRIX_METALLOPROTEIN", "PROTEOGLYCAN", "ELASTIC_FIBRE"),
    "Cytoskeleton & motility" = c(
      "CYTOSKELET", "ACTIN", "TUBULIN", "MICROTUBUL", "RHO_GTPASE",
      "CILIUM", "CILIARY", "CELL_MIGRATION", "CHEMOTAXIS", "LAMELLIPOD",
      "MYOSIN", "KINESIN", "DYNEIN"),
    "Vascular, platelet & coagulation" = c(
      "ANGIOGENESIS", "COAGULATION", "PLATELET", "HEMOSTASIS", "FIBRIN",
      "VASCULAR", "BLOOD_BRAIN_BARRIER", "ENDOTHELIAL", "VASCULATURE",
      "COMPLEMENT_AND_COAGULATION"),
    "Hormone & sex-steroid signaling" = c(
      "ESTROGEN", "ANDROGEN", "TESTOSTERON", "PROGESTER", "GONADOTROP",
      "PROLACTIN", "THYROID_HORMONE", "GLUCOCORTICOID", "CORTISOL",
      "ALDOSTERONE", "RETINOIC_ACID", "VITAMIN_D"),
    "Development & differentiation" = c(
      "DIFFERENTIATION", "STEM_CELL", "MYOGENESIS", "OSTEOBLAST",
      "ADIPOCYTE_DIFFERENTIATION", "NEURAL_CREST", "EMBRYONIC", "MORPHOGENESIS",
      "PATTERN_SPECIFICATION", "PLURIPOTENCY", "HEMATOPOIE", "ERYTHRO"),
    "Xenobiotic & drug metabolism" = c(
      "XENOBIOTIC", "CYTOCHROME_P450", "DRUG_METABOLISM", "_CYP",
      "GLUCURONIDATION", "PHASE_I", "PHASE_II_CONJUGATION", "METABOLISM_OF_XENOBIOTICS")
  )
}

# ---------------------------------------------------------------------------
# .nk_pathway_theme_table()
# The shipped curated MSigDB -> theme lookup (data/pathway_themes.rda). Built
# by data-raw/build_pathway_themes.R from the Reactome hierarchy, GO:BP anchor
# terms, a Hallmark hand map, and keyword rules. Returns NULL if unavailable.
# ---------------------------------------------------------------------------
.nk_theme_tbl_cache <- new.env(parent = emptyenv())
.nk_pathway_theme_table <- function() {
  if (!is.null(.nk_theme_tbl_cache$tbl)) return(.nk_theme_tbl_cache$tbl)
  tbl <- get0("pathway_themes", envir = asNamespace("scSidekick"), inherits = FALSE)
  if (is.null(tbl)) {
    tbl <- tryCatch({
      e <- new.env()
      utils::data("pathway_themes", package = "scSidekick", envir = e)
      get0("pathway_themes", envir = e, inherits = FALSE)
    }, error = function(e) NULL)
  }
  .nk_theme_tbl_cache$tbl <- tbl
  tbl
}

# ---------------------------------------------------------------------------
# .nk_pathway_theme_of()
# Vectorized first-match keyword classifier over gene-set names. Sets with no
# rule hit come back as NA (the caller falls them back to set_class).
# ---------------------------------------------------------------------------
.nk_pathway_theme_of <- function(gs_name, rules = NULL) {
  rules <- rules %||% .nk_pathway_theme_rules()
  up  <- toupper(as.character(gs_name))
  out <- rep(NA_character_, length(up))
  for (theme in names(rules)) {
    hit <- is.na(out) & Reduce(`|`, lapply(rules[[theme]], function(k) grepl(k, up, fixed = TRUE)))
    out[which(hit)] <- theme
  }
  out
}


#' Assign a biological theme to pathway / gene-set names
#'
#' @description
#' Groups MSigDB-style gene-set names (Hallmark, Reactome, KEGG,
#' WikiPathways, GO:BP) into a fixed vocabulary of ~25 biological themes -
#' "Oxidative phosphorylation & mitochondria", "Innate immune & inflammatory
#' signaling", "Cell cycle, DNA damage & senescence", and so on - using
#' first-match keyword rules on the set name. Deterministic and offline.
#' Names with no rule hit return \code{NA}.
#'
#' Used by \code{\link{SummarizePathways}} to collapse a large enrichment
#' result into a few interpretable rows.
#'
#' @param gs_name Character vector of gene-set names.
#' @param rules Optional named list of \code{theme = c(keyword, ...)} rules to
#'   override the built-in set (see \code{scSidekick:::.nk_pathway_theme_rules}).
#'
#' @return A character vector the same length as \code{gs_name}
#'   (\code{NA} where no rule matched).
#' @export
#'
#' @examples
#' PathwayTheme(c("HALLMARK_OXIDATIVE_PHOSPHORYLATION",
#'                "REACTOME_NEUTROPHIL_DEGRANULATION",
#'                "KEGG_CELL_CYCLE", "WP_EBOLA_VIRUS_INFECTION_IN_HOST"))
PathwayTheme <- function(gs_name, rules = NULL) {
  .nk_pathway_theme_of(gs_name, rules)
}
