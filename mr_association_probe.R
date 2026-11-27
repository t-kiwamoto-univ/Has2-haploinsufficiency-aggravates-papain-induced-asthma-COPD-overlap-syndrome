# When a formatted record is absent, distinguish verified absence from a failed
# request. Preserve these diagnostic responses along with the formatted response.
probe_missing <- function(snps, id, proxies) {
  reply <- ieugwasr::api_query("associations", query = list(variant = unname(as.list(snps)),
    id = list(id), proxies = proxies, r2 = 0.8, align_alleles = 1,
    palindromes = 1, maf_threshold = 0.3))
  httr::stop_for_status(reply)
  if (httr::status_code(reply) != 200L) stop("Unexpected HTTP status for association query.")
  body <- httr::content(reply, as = "text", encoding = "UTF-8")
  if (!startsWith(trimws(body), "[")) stop("Unexpected association response.")
  rows <- jsonlite::fromJSON(body, simplifyVector = FALSE)
  for (row in rows) {
    if (!is.list(row) || !identical(row$id, id) || !isTRUE(row$rsid %in% snps) ||
        !all(c("beta", "se", "ea", "nea", "p") %in% names(row))) {
      stop("Invalid association for requested ID/SNP.")
    }
  }
  rows
}

# Check only targets missing from the formatted outcome response.
probe_missing_targets <- function(snps, id, study_info = ieugwasr::gwasinfo) {
  if (!length(snps)) return(list())
  meta <- study_info(id = id)
  if (!is.data.frame(meta) || !id %in% meta$id) stop("Study availability could not be confirmed.")
  direct <- probe_missing(snps, id, 0L)
  with_proxies <- probe_missing(snps, id, 1L)
  c(direct, with_proxies)
}
