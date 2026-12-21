suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
  library(GO.db)
  library(AnnotationDbi)
})
PROJECT_DIR <- "D:/WJC/others/TW/ATAC"  # e.g. "D:/ATAC"; leave as "." when project root is active
# 修改为此前脚本生成的完整结果表
input_file <- paste0(
  "D:/WJC/others/TW/ATAC/results/figure2/Figure2E_gene_annotation/",
  "Figure2E_all_points_peak_gene_function_statistics.tsv"
)

output_dir <- paste0(
  "D:/WJC/others/TW/ATAC/results/figure2/Figure2E_gene_annotation/",
  "GO_targeted_postprocessing"
)

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

dat <- readr::read_tsv(
  input_file,
  show_col_types = FALSE
)

required_cols <- c("GO_BP_IDs", "GO_BP_terms")

missing_cols <- setdiff(required_cols, colnames(dat))

if (length(missing_cols) > 0) {
  stop(
    "输入表缺少以下列：",
    paste(missing_cols, collapse = ", ")
  )
}

# 高层级 GO 锚点
target_go_themes <- list(
  
  DNA_repair = c(
    "GO:0006281"
  ),
  
  DNA_damage_response = c(
    "GO:0006974"
  ),
  
  DNA_damage_induced_apoptosis = c(
    "GO:0008630"
  ),
  
  Growth = c(
    "GO:0040007"
  ),
  
  Cell_proliferation = c(
    "GO:0008283"
  ),
  
  Cell_cycle = c(
    "GO:0007049"
  ),
  
  Aging = c(
    "GO:0007568"
  ),
  
  Cellular_senescence = c(
    "GO:0090398"
  ),
  
  Telomere_maintenance = c(
    "GO:0000723"
  ),
  
  Response_to_oxidative_stress = c(
    "GO:0006979"
  ),
  
  Oxidative_stress_related_apoptosis = c(
    "GO:1903378"
  ),
  
  Chromatin_organization = c(
    "GO:0006325"
  ),
  
  Apoptosis = c(
    "GO:0006915"
  ),
  
  Autophagy = c(
    "GO:0006914"
  ),
  
  Mitochondrial_dynamics = c(
    "GO:0008053"
  ),
  
  Cell_differentiation = c(
    "GO:0030154"
  )
)

# 把 GO ID 字符串拆成长表
# 假设 GO_BP_IDs 以 ; 分隔
go_long <- dat %>%
  dplyr::mutate(
    row_id = dplyr::row_number(),
    GO_BP_IDs = dplyr::na_if(GO_BP_IDs, "")
  ) %>%
  tidyr::separate_rows(
    GO_BP_IDs,
    sep = "\\s*;\\s*"
  ) %>%
  dplyr::mutate(
    GO_BP_IDs = stringr::str_trim(GO_BP_IDs)
  ) %>%
  dplyr::filter(
    !is.na(GO_BP_IDs),
    stringr::str_detect(
      GO_BP_IDs,
      "^GO:[0-9]{7}$"
    )
  ) %>%
  dplyr::distinct(
    row_id,
    GO_BP_IDs,
    .keep_all = TRUE
  )

# 判断一个直接 GO term 是否属于某个上位主题
is_descendant_or_self <- function(go_id, anchor_ids) {
  
  # 处理空值或格式异常
  if (
    length(go_id) != 1L ||
    is.na(go_id) ||
    !nzchar(go_id)
  ) {
    return(FALSE)
  }
  
  # 当前 GO term 本身就是目标锚点
  if (go_id %in% anchor_ids) {
    return(TRUE)
  }
  
  # 查询该 GO term 的所有上级节点
  ancestors <- AnnotationDbi::mget(
    x = go_id,
    envir = GO.db::GOBPANCESTOR,
    ifnotfound = NA
  )[[1]]
  
  # GO ID 不存在、已废弃或不属于 BP
  if (
    length(ancestors) == 0L ||
    all(is.na(ancestors))
  ) {
    return(FALSE)
  }
  
  ancestors <- as.character(ancestors)
  ancestors <- ancestors[!is.na(ancestors)]
  
  any(anchor_ids %in% ancestors)
}


#------------------------------------------------------------
# 预先提取所有 GO-BP term 的祖先节点
#------------------------------------------------------------

all_go_ids <- unique(go_long$GO_BP_IDs)

go_ancestor_map <- AnnotationDbi::mget(
  x = all_go_ids,
  envir = GO.db::GOBPANCESTOR,
  ifnotfound = NA
)

# 将未匹配或无祖先的 GO ID 转为空字符向量
go_ancestor_map <- lapply(
  go_ancestor_map,
  function(x) {
    
    if (
      length(x) == 0L ||
      all(is.na(x))
    ) {
      return(character(0))
    }
    
    x <- as.character(x)
    x[!is.na(x)]
  }
)

#------------------------------------------------------------
# 判断 GO term 是否属于某个目标主题
#------------------------------------------------------------

is_descendant_or_self_cached <- function(
    go_id,
    anchor_ids,
    ancestor_map
) {
  
  if (
    length(go_id) != 1L ||
    is.na(go_id) ||
    !nzchar(go_id)
  ) {
    return(FALSE)
  }
  
  # GO term 本身即锚点
  if (go_id %in% anchor_ids) {
    return(TRUE)
  }
  
  ancestors <- ancestor_map[[go_id]]
  
  if (
    is.null(ancestors) ||
    length(ancestors) == 0L
  ) {
    return(FALSE)
  }
  
  any(anchor_ids %in% ancestors)
}

#------------------------------------------------------------
# 为每个 GO term 判断所属目标主题
#------------------------------------------------------------

theme_evidence <- lapply(
  names(target_go_themes),
  function(theme_name) {
    
    anchor_ids <- target_go_themes[[theme_name]]
    
    go_long %>%
      dplyr::mutate(
        target_theme = theme_name,
        matched = vapply(
          GO_BP_IDs,
          FUN = is_descendant_or_self_cached,
          FUN.VALUE = logical(1),
          anchor_ids = anchor_ids,
          ancestor_map = go_ancestor_map
        )
      ) %>%
      dplyr::filter(matched) %>%
      dplyr::select(
        row_id,
        GO_BP_IDs,
        target_theme
      )
  }
) %>%
  dplyr::bind_rows()

# 补充直接 GO term 名称
go_term_names <- AnnotationDbi::Term(
  GO.db::GOTERM
)

theme_evidence <- theme_evidence %>%
  dplyr::mutate(
    direct_GO_term = unname(
      go_term_names[GO_BP_IDs]
    )
  ) %>%
  dplyr::distinct()

# 每个点汇总所属功能主题
theme_summary <- theme_evidence %>%
  dplyr::group_by(row_id) %>%
  dplyr::summarise(
    targeted_GO_hit = TRUE,
    targeted_GO_categories = paste(
      sort(unique(target_theme)),
      collapse = "; "
    ),
    targeted_GO_evidence = paste(
      unique(
        paste0(
          target_theme,
          ": ",
          GO_BP_IDs,
          " [",
          direct_GO_term,
          "]"
        )
      ),
      collapse = "; "
    ),
    n_targeted_GO_direct_terms =
      dplyr::n_distinct(GO_BP_IDs),
    .groups = "drop"
  )

# 合并回完整结果
dat_targeted <- dat %>%
  dplyr::mutate(
    row_id = dplyr::row_number()
  ) %>%
  dplyr::left_join(
    theme_summary,
    by = "row_id"
  ) %>%
  dplyr::mutate(
    targeted_GO_hit = dplyr::coalesce(
      targeted_GO_hit,
      FALSE
    ),
    targeted_GO_categories = dplyr::coalesce(
      targeted_GO_categories,
      ""
    ),
    targeted_GO_evidence = dplyr::coalesce(
      targeted_GO_evidence,
      ""
    ),
    n_targeted_GO_direct_terms = dplyr::coalesce(
      n_targeted_GO_direct_terms,
      0L
    )
  )

# 为每个主题增加 TRUE/FALSE 列
for (theme_name in names(target_go_themes)) {
  
  new_column <- paste0("GO_theme_", theme_name)
  
  dat_targeted[[new_column]] <-
    stringr::str_detect(
      dat_targeted$targeted_GO_categories,
      paste0(
        "(^|; )",
        stringr::fixed(theme_name),
        "($|;)"
      )
    )
}

# 输出全部点
readr::write_tsv(
  dat_targeted %>%
    dplyr::select(-row_id),
  file.path(
    output_dir,
    "Figure2E_all_points_targeted_GO.tsv"
  )
)

# 输出至少命中一个重点功能的点
readr::write_tsv(
  dat_targeted %>%
    dplyr::filter(targeted_GO_hit) %>%
    dplyr::select(-row_id),
  file.path(
    output_dir,
    "Figure2E_targeted_GO_points_only.tsv"
  )
)

# 输出 GO 证据长表
evidence_output <- theme_evidence %>%
  dplyr::left_join(
    dat %>%
      dplyr::mutate(row_id = dplyr::row_number()),
    by = "row_id"
  )

readr::write_tsv(
  evidence_output,
  file.path(
    output_dir,
    "Figure2E_targeted_GO_evidence_long.tsv"
  )
)

message(
  "GO 后处理完成，结果输出至：",
  normalizePath(output_dir)
)
