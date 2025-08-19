#install.packages("Rdiagnosislist")
#install.packages("data.table")
#install.packages("readxl")
#install.packages("here")
#install.packages("tidyverse")
#install.packages("opencodecounts")
#install.packages("curl", dependencies = TRUE)
#install.packages(c("htmltools", "knitr"))
#install.packages("markdown") 

library(data.table)
library(Rdiagnosislist)
library(readxl)
library(here)
library(tidyverse)
library(opencodecounts)
library(markdown)
library(htmltools)
library(bit64)

# Load SNOMED International + UK
SNOMED <- loadSNOMED(c(
  here("data", "SnomedCT_InternationalRF2_PRODUCTION_20250701T120000Z"),
  here("data", "SnomedCT_UKClinicalRF2_PRODUCTION_20250604T000001Z")
), active_only = FALSE)


# Extract ICD-10 mapping
ids_icd10 <- as.integer64(c("447562003",           # ICD-10 complex map (INTERNATIONAL EDITION)
                            "999002271000000101")) # ICD-10 5th Ed complex map (UK EDITION)
map <- SNOMED$EXTENDEDMAP[
  active == 1 # Filter to active maps only
  & refsetId %in% ids_icd10 # Filter to ICD-10 maps only
  & mapTarget != "", # Remove any without a mapTarget
  .(refsetId, snomed = referencedComponentId, icd10 = mapTarget,
    active, mapGroup, mapPriority, mapRule, mapAdvice, mapTarget, mapBlock, mapCategoryId)
]

#map[snomed == as.integer64("64586002")]
#map[icd10 == "I63.2"]

#map <- SNOMED$EXTENDEDMAP[moduleId == 449080006 & mapTarget != '',
#                   list(snomed = referencedComponentId, icd10 = mapTarget)]

# Load SNOMED UK Edition 
SNOMED_UK <- loadSNOMED(here("data", "SnomedCT_UKClinicalRF2_PRODUCTION_20250604T000001Z"), active_only = FALSE)

# Get concept status & edition mapping
snomed_status <- SNOMED$CONCEPT[, .(snomed = as.character(id), active)]
snomed_status[, edition := "🌐"]

snomed_status_uk <- SNOMED_UK$CONCEPT[, .(snomed = as.character(id), active)]
snomed_status_uk[, edition := "🇬🇧"]

snomed_status_combined <- rbind(snomed_status, snomed_status_uk)

# Remove any duplicates keeping International as preference
snomed_status_map <- snomed_status_combined %>%
  arrange(snomed, edition) %>%  # "International" comes before "UK"
  distinct(snomed, .keep_all = TRUE)

# Load GDB icd-10 mapping document
gbd_mapping_to_icd_10_old <- read_xlsx(here("data", "OpenSafely_ICD_10_mapping_v1.xlsx"), sheet = "icd_10_mapping")

head(gbd_mapping_to_icd_10_old, 20)

gbd_mapping_to_icd_10 <-
  read_csv(here("data", "full_map_34.csv")) %>%
  filter(code_system_name == "ICD 10 diagnosis codes") # Filter out any ICD 9 codes.


head(gbd_mapping_to_icd_10, 20)

# Get OpenCodeCounts summary of code usage
snomed_usage_summary <- snomed_usage %>%
  group_by(snomed_code) %>%
  summarise(code_count = sum(usage, na.rm = TRUE), .groups = "drop")


map_and_compare_codelists <- function(cause_bundle_name,
                                      cause_bundle_type,
                                      comment_text,
                                      opencode_path,
                                      opencode_refset_path = NULL,
                                      gbd_mapping_df = gbd_mapping_to_icd_10,
                                      snomed_map_df = map,
                                      snomed_status_map_df = snomed_status_map,
                                      snomed_descriptions_df = SNOMED$DESCRIPTION,
                                      snomed_usage_summary_df = snomed_usage_summary) {
  
  # Step 1: Get ICD-10 codes for the given cause
  if (cause_bundle_type == "cause") {
    icd10_codes <- gbd_mapping_df %>%
      filter(cause_name == cause_bundle_name) %>%
      select(cause_name, cause_code) %>%
      rename(icd10 = cause_code)
    
  } else if (cause_bundle_type == "bundle") {
    icd10_codes <- gbd_mapping_df %>%
      filter(bundle_name == cause_bundle_name) %>%
      select(bundle_name, cause_code) %>%
      rename(icd10 = cause_code)
    
  } else {
    stop("cause_bundle_type must be either 'cause' or 'bundle'")
  }
  
  
  # Step 2: Join with SNOMED-to-ICD map
  mapped_snomed <- inner_join(snomed_map_df, icd10_codes, by = "icd10") %>%
    mutate(snomed = as.character(snomed))
  
  # Step 3: Join SNOMED descriptions
  snomed_descriptions_df <- snomed_descriptions_df %>%
    mutate(conceptId = as.character(conceptId))
  
  snomed_descriptions_df <- snomed_descriptions_df %>%
    select(conceptId, term) %>%
    distinct(conceptId, .keep_all = TRUE)
  
  if (cause_bundle_type == "cause") {
    mapped_snomed <- mapped_snomed %>%
      left_join(snomed_descriptions_df, by = c("snomed" = "conceptId")) %>%
      select(snomed, icd10, cause_bundle_col = cause_name, term)
  } else if (cause_bundle_type == "bundle") {
    mapped_snomed <- mapped_snomed %>%
      left_join(snomed_descriptions_df, by = c("snomed" = "conceptId")) %>%
      select(snomed, icd10, cause_bundle_col = bundle_name, term)
  }
  
  # Step 4a: Load OpenCodelists.org codelist
  ocl <- data.frame(get_codelist(opencode_path)) %>%
    rename(snomed = code)
  
  # Step 4b: Load OpenCodelists.org refset codelist
  if (!is.null(opencode_refset_path)) {
    ocl_refset <- data.frame(get_codelist(opencode_refset_path)) %>%
      rename(snomed = code)
  }
  
  # Step 4c: Create code to term mapping record safely
  code_term_sources <- list(
    mapped_snomed %>% select(snomed, term),
    ocl %>% select(snomed, term)
  )
  
  # If ocl_refset exists, add it
  if (exists("ocl_refset")) {
    code_term_sources <- append(code_term_sources, list(ocl_refset %>% select(snomed, term)))
  }
  
  # Bind rows and keep one term per SNOMED code
  code_term_map <- bind_rows(code_term_sources) %>%
    distinct(snomed, .keep_all = TRUE)
  
  # Step 5: Add source flags
  mapped_snomed_tagged <- mapped_snomed %>%
    select(snomed) %>%
    mutate(in_mapped = TRUE)
  
  ocl_tagged <- ocl %>%
    select(snomed) %>%
    mutate(in_created = TRUE)
  
  if (!is.null(opencode_refset_path)) {
    ocl_refset_tagged <- ocl_refset %>%
      select(snomed) %>%
      mutate(in_refset = TRUE)
  } else {
    ocl_refset_tagged <- tibble(snomed = character(), in_refset = logical())
  }
  
  # Step 6: Full join to create master presence table
  sources_combined <- mapped_snomed_tagged %>%
    full_join(ocl_tagged, by = "snomed") %>%
    { if (!is.null(ocl_refset_tagged)) full_join(., ocl_refset_tagged, by = "snomed") else . } %>%
    mutate(
      in_mapped = replace_na(in_mapped, FALSE),
      in_created = replace_na(in_created, FALSE),
      in_refset = replace_na(in_refset, FALSE)
    )
  
  # Step 6b: Add international edition signifyer to sources combined
  sources_combined <- sources_combined %>%
    left_join(snomed_status_map_df, by = "snomed") %>%
    mutate(
      active = as.logical(active),
      active = ifelse(active, "✔️", "✖️")
    )
  
  # Step 6c: Remove duplicates
  sources_combined <- sources_combined %>%
    distinct()
  
  sources_combined <- sources_combined %>%
    left_join(
      code_term_map %>% select(snomed, term),
      by = "snomed"
    )
  
  # Step 6d: Re-order columms
  sources_combined <- sources_combined %>%
    select(snomed, term, everything())
  
  # Step 6e: Add code counts and sort
  sources_combined <- sources_combined %>%
    left_join(snomed_usage_summary_df, by = c("snomed" = "snomed_code")) %>%
    arrange(desc(code_count))
  
  # Step 6f: Colour code included/excluded
  sources_combined <- sources_combined %>%
    mutate(
      in_mapped_i = ifelse(in_mapped, "✅", "❌"),
      in_created_i = ifelse(in_created, "✅", "❌"),
      in_refset_i = ifelse(in_refset, "✅", "❌")
    )
  
  # Total usage from all codes in sources_combined
  total_usage <- sources_combined %>%
    summarise(total = sum(code_count, na.rm = TRUE)) %>%
    pull(total)
  
  sources_combined <- sources_combined %>%
    mutate(
      usage_percent = round((replace_na(code_count, 0) / total_usage) * 100, 1)
    )
    
  # Step 7: Derive subsets
  in_all <- sources_combined %>%
    filter(in_mapped & in_created & in_refset)
  
  in_two <- sources_combined %>%
    filter(in_mapped + in_created + in_refset == 2)
  
  mapped_only <- sources_combined %>%
    filter(in_mapped & !in_created & !in_refset)
  
  created_only <- sources_combined %>%
    filter(in_created & !in_mapped & !in_refset)
  
  refset_only <- sources_combined %>%
    filter(in_refset & !in_mapped & !in_created)
  
  mapped_only <- mapped_only %>%
    left_join(
      mapped_snomed %>%
        select(snomed, icd10) %>%
        distinct(snomed, .keep_all = TRUE),
      by = "snomed"
    )
  
  # Step 8: Calculate coverage
  
  
  # Usage from mapped_only codes
  mapped_usage <- mapped_only %>%
    summarise(mapped = sum(code_count, na.rm = TRUE)) %>%
    pull(mapped)
  
  # Usage from created_only codes
  created_usage <- created_only %>%
    summarise(created = sum(code_count, na.rm = TRUE)) %>%
    pull(created)
  
  # Usage from refset_only codes
  refset_usage <- refset_only %>%
    summarise(refset = sum(code_count, na.rm = TRUE)) %>%
    pull(refset)
  
  mapped_pct <- round(100 * mapped_usage / total_usage, 1)
  created_pct <- round(100 * created_usage / total_usage, 1)
  refset_pct <- round(100 * refset_usage / total_usage, 1)
  
  # Step 8: Create safe filename
  safe_cause_name <- gsub("[^a-zA-Z0-9]+", "_", tolower(cause_bundle_name))
  report_file <- paste0("snomed_mapping_", safe_cause_name, ".html")
  
  comment_html <- HTML(markdown::markdownToHTML(text = comment_text, fragment.only = TRUE))
  
  # Step 9: Build styled HTML report
  html_report <- htmltools::tags$html(
    htmltools::tags$head(
      htmltools::tags$title(cause_bundle_name),
      htmltools::tags$style(htmltools::HTML("
      body {
        font-family: 'Segoe UI', 'Helvetica Neue', sans-serif;
        margin: 2em;
        color: #333;
      }
      h1, h2 {
        font-weight: 600;
      }
      table {
        border-collapse: collapse;
        width: 70%;
        margin-bottom: 2em;
      }
      th, td {
        border: 1px solid #ddd;
        padding: 8px;
      }
      th {
        background-color: #f9f9f9;
      }
    "))
    ),
    htmltools::tags$body(
      htmltools::tags$h1(cause_bundle_name),
      
      htmltools::tags$div(comment_html),
      
      htmltools::tags$h2(paste("ICD-10 Mapped Only - coverage =", mapped_pct, "%")),
      htmltools::HTML(knitr::kable(
        mapped_only %>% select(snomed, term, icd10, active, edition, code_count, usage_percent),
        format = "html",
        table.attr = "style='width:70%'"
      )),
      
      htmltools::tags$h2(paste("SNOMED CT Created Only - coverage =", created_pct, "%")),
      htmltools::HTML(knitr::kable(
        created_only %>% select(snomed, term, active, edition, code_count, usage_percent),
        format = "html",
        table.attr = "style='width:70%'"
      )),
      
      # Conditionally include Refset Only section
      if (!is.null(opencode_refset_path)) list(
        htmltools::tags$h2(paste("Refset Only - coverage =", refset_pct, "%")),
        htmltools::HTML(knitr::kable(
          refset_only %>% select(snomed, term, active, edition, code_count, usage_percent),
          format = "html",
          table.attr = "style='width:70%'"
        ))
      ),
      
      # Conditionally handle In Two Sources table
      {
        if (!is.null(opencode_refset_path)) {
          in_two_table <- in_two %>%
            select(snomed, term, active, edition, in_mapped_i, in_created_i, in_refset_i, code_count, usage_percent)
        } else {
          in_two_table <- in_two %>%
            select(snomed, term, active, edition, in_mapped_i, in_created_i, code_count, usage_percent)
        }
        
        list(
          htmltools::tags$h2("In Two Sources"),
          htmltools::HTML(knitr::kable(
            in_two_table,
            format = "html",
            table.attr = "style='width:70%'"
          ))
        )
      },
      
      # Conditionally include In All Three Sources section
      if (!is.null(opencode_refset_path)) list(
        htmltools::tags$h2("In All Three Sources"),
        htmltools::HTML(knitr::kable(
          in_all %>% select(snomed, term, active, edition, in_mapped_i, in_created_i, in_refset_i, code_count, usage_percent),
          format = "html",
          table.attr = "style='width:70%'"
        ))
      )
    )
  )
  
  
  
  htmltools::save_html(html_report, file = file.path("comparison", report_file))
}

results <- map_and_compare_codelists(
  cause_bundle_name = "Multiple sclerosis",
  cause_bundle_type = "cause",
  comment_text = "
All methods are likely to produce a high capture rate of relevant codes.  
Some incorrect codes captured by ICD-10 mapping method.
Created codelist doesn't capture inactive codes or 'due to ..' type codes.
",
  opencode_path = "user/chriswood/test-multiple-sclerosis/649536bc",
  opencode_refset_path = "nhsd-primary-care-domain-refsets/ms_cod/0355fd2d"
)

results <- map_and_compare_codelists(
  cause_bundle_name = "Schizophrenia",
  cause_bundle_type = "cause",
  comment_text <- "
Catatonia codes mapped as in ICD-10 under schizophrenia but now generally considered distinct from schizophrenia.
NHS Refset not used as includes other serious mental illnesses e.g BPAD.
Chronic schizophrenia not picked up with mapping - 68k uses.
  ",
  opencode_path = "user/chriswood/test-schizophrenia/4b85c387/",
  opencode_refset_path = NULL
)

results <- map_and_compare_codelists(
  cause_bundle_name = "Ischemic stroke",
  cause_bundle_type = "cause",
  comment_text <- "
Complex hierarchy - no single parent term to cover ischaemic stroke.
ICD-10 mapped includes inappropriate codes like 'Carotid artery stenosis' and none specific types like 'Right sided CVA'.
NHS Refset is for non-haemorrhagic strokes - not used for now as likely to be broader than required.
",
  opencode_path = "user/chriswood/test-ischaemic-stroke/5d1e0675/",
  opencode_refset_path = NULL
)

results <- map_and_compare_codelists(
  cause_bundle_name = "Falls",
  cause_bundle_type = "cause",
  comment_text <- "
ICD-10 mapping misses 2 most important codes - 'Falls' and 'Recurrent falls'.
ICD-10 mapping and refset misses 'Elderly fall'
Refset mainly seems focused on medical rather than accidental falls.
",
  opencode_path = "user/chriswood/gbd-test-falls/6e1539c8/",
  opencode_refset_path = "nhsd-primary-care-domain-refsets/falls_cod/20250627/"
)

results <- map_and_compare_codelists(
  cause_bundle_name = "Osteoarthritis all",
  cause_bundle_type = "bundle",
  comment_text <- "
Need to clarify intent of 'Osteoarthritis all' - relook at ICD-10 mapping seems to exclude knee, hip.
ICD-10 mapping excludes 'Osteoarthritis' code' 6 million uses
",
  opencode_path = "user/chriswood/gbd-test-osteoarthritis/2599a01f/",
  opencode_refset_path = NULL
)


# Other gynecological benign breast disorders
results <- map_and_compare_codelists(
  cause_bundle_name = "Other gynecological benign breast disorders",
  cause_bundle_type = "bundle",
  comment_text <- "
Comments
",
  opencode_path = "user/chriswood/gbd-test-benign-breast-disorder/0c8a2cea/",
  opencode_refset_path = NULL
)



# menstrual disorders
results <- map_and_compare_codelists(
  cause_bundle_name = "menstrual disorders",
  cause_bundle_type = "bundle",
  comment_text <- "
Comments
",
  opencode_path = "user/chriswood/gbd-test-menstrual-disorders/737ab9b4/",
  opencode_refset_path = NULL
)


# Total gallbladder and biliary diseases

results <- map_and_compare_codelists(
  cause_bundle_name = "Total gallbladder and biliary diseases",
  cause_bundle_type = "bundle",
  comment_text <- "
Comments
",
  opencode_path = "user/chriswood/gbd-test-biliary-tract/5a6b467f/",
  opencode_refset_path = NULL
)

