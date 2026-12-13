# =============================================================================
# pdf_embed.R
#
# Writes a figure's disclosure and full legend INTO the PDF file, so the text
# travels with the figure when it is copied, emailed or archived:
#   * Subject / Keywords / Creator in the document Info dictionary (shown in
#     every viewer's Document Properties),
#   * the full legend as a custom Info entry (readable from R with
#     pdftools::pdf_info(file)$keys),
#   * the full legend as the XMP description (the standard place Illustrator,
#     Acrobat and Bridge read).
#
# This is done as a standard PDF "incremental update": new objects are appended
# after the existing ones and the original bytes (the drawing) are never
# changed. The result is checked, and the original file is restored if anything
# looks wrong, so a failure can never damage a saved figure.
# =============================================================================

.nk_pdf_hex16 <- function(v) paste0("<FEFF", paste(sprintf("%04X", utf8ToInt(enc2utf8(v))), collapse = ""), ">")

.nk_xml_escape <- function(x) {
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}

# Returns TRUE when the metadata was written and verified, FALSE (with the file
# left exactly as it was) otherwise.
.nk_pdf_embed <- function(path, subject = NULL, keywords = NULL, creator = NULL,
                          legend = NULL) {
  if (!file.exists(path)) return(FALSE)
  original <- readBin(path, "raw", file.size(path))
  wrote    <- FALSE
  # Only undo what we did: a file we never wrote to (for example a PDF whose
  # device is still open) is left completely alone.
  restore  <- function() { if (wrote) try(writeBin(original, path), silent = TRUE); FALSE }

  ok <- tryCatch({
    # for pattern matching only: bytes outside ASCII (the PDF header comment is
    # binary by design) are replaced so the text is valid in any locale
    ascii <- original
    ascii[ascii > as.raw(127) | ascii == as.raw(0)] <- as.raw(63)
    txt <- rawToChar(ascii)
    if (!grepl("^%PDF-", txt) || !grepl("\nxref\\s", txt)) stop("not a classic-xref PDF")
    if (!grepl("%%EOF\\s*$", substr(txt, max(1L, nchar(txt) - 64L), nchar(txt)))) stop("PDF is not complete")
    sx   <- regmatches(txt, gregexpr("startxref\\s+[0-9]+", txt))[[1]]
    prev <- as.integer(sub("startxref\\s+", "", utils::tail(sx, 1)))
    tr   <- utils::tail(regmatches(txt, gregexpr("trailer\\s*<<[^>]*>>", txt))[[1]], 1)
    if (!length(tr)) stop("no trailer")
    size <- as.integer(sub(".*/Size ([0-9]+).*", "\\1", tr))
    root <- as.integer(sub(".*/Root ([0-9]+) .*", "\\1", tr))
    info <- suppressWarnings(as.integer(sub(".*/Info ([0-9]+) .*", "\\1", tr)))
    if (is.na(size) || is.na(root)) stop("cannot read trailer")

    last_obj <- function(n) {
      m <- regmatches(txt, gregexpr(sprintf("(?s)(^|\n)%d 0 obj\\s*<<.*?>>\\s*endobj", n), txt, perl = TRUE))[[1]]
      if (length(m)) utils::tail(m, 1) else ""
    }
    new_n <- size
    if (is.na(info) || !nzchar(last_obj(info))) { info <- new_n; new_n <- new_n + 1L }

    # ---- Info dictionary: keep existing simple entries, add/replace ours ----
    fields <- c(
      if (!is.null(subject))  list(Subject = subject),
      if (!is.null(keywords)) list(Keywords = keywords),
      if (!is.null(creator))  list(Creator = creator),
      if (!is.null(legend))   list(scSidekickLegend = legend))
    old_ob <- last_obj(info)
    old <- regmatches(old_ob, gregexpr("/[A-Za-z]+ (\\((?:\\\\.|[^)\\\\])*\\)|<[0-9A-Fa-f]+>)",
                                       old_ob, perl = TRUE))[[1]]
    keep <- old[!sub(" .*", "", old) %in% paste0("/", names(fields))]
    info_body <- paste0("<<\n", paste(c(keep, paste0("/", names(fields), " ",
                          vapply(fields, .nk_pdf_hex16, ""))), collapse = "\n"), "\n>>")

    out <- original; entries <- list()
    add <- function(n, bytes) {
      entries[[length(entries) + 1L]] <<- c(n = n, off = length(out))
      out <<- c(out, bytes)
    }
    add(info, charToRaw(sprintf("\n%d 0 obj\n%s\nendobj\n", info, info_body)))

    # ---- XMP description + catalog pointer to it ----
    if (!is.null(legend)) {
      xmp <- paste0(
        "<?xpacket begin=\"\ufeff\" id=\"W5M0MpCehiHzreSzNTczkc9d\"?>\n",
        "<x:xmpmeta xmlns:x=\"adobe:ns:meta/\"><rdf:RDF xmlns:rdf=\"http://www.w3.org/1999/02/22-rdf-syntax-ns#\">",
        "<rdf:Description rdf:about=\"\" xmlns:dc=\"http://purl.org/dc/elements/1.1/\">",
        "<dc:description><rdf:Alt><rdf:li xml:lang=\"x-default\">", .nk_xml_escape(legend),
        "</rdf:li></rdf:Alt></dc:description></rdf:Description></rdf:RDF></x:xmpmeta>\n",
        "<?xpacket end=\"w\"?>")
      xb <- charToRaw(enc2utf8(xmp)); mn <- new_n; new_n <- new_n + 1L
      add(mn, c(charToRaw(sprintf("\n%d 0 obj\n<< /Type /Metadata /Subtype /XML /Length %d >>\nstream\n", mn, length(xb))),
                xb, charToRaw("\nendstream\nendobj\n")))
      cat_ob   <- last_obj(root)
      cat_body <- sub("(?s)^.*?<<(.*)>>\\s*endobj.*$", "\\1", cat_ob, perl = TRUE)
      cat_body <- gsub("/Metadata [0-9]+ [0-9]+ R", "", cat_body)         # replace an older one
      add(root, charToRaw(sprintf("\n%d 0 obj\n<<%s /Metadata %d 0 R>>\nendobj\n", root, cat_body, mn)))
    }

    xo <- length(out)
    entries <- entries[order(vapply(entries, `[`, 0, "n"))]
    xr <- "xref\n"; i <- 1L
    while (i <= length(entries)) {
      j <- i
      while (j < length(entries) && entries[[j + 1L]]["n"] == entries[[j]]["n"] + 1) j <- j + 1L
      xr <- paste0(xr, sprintf("%d %d\n", entries[[i]]["n"], j - i + 1L),
                   paste(vapply(i:j, function(k) sprintf("%010d 00000 n \n", entries[[k]]["off"] + 1L), ""),
                         collapse = ""))
      i <- j + 1L
    }
    xr <- paste0(xr, sprintf("trailer\n<< /Size %d /Root %d 0 R /Info %d 0 R /Prev %d >>\nstartxref\n%d\n%%%%EOF\n",
                             new_n, root, info, prev, xo))
    wrote <- TRUE
    writeBin(c(out, charToRaw(xr)), path)

    # ---- verify; the drawing bytes must be untouched and the file readable ----
    after <- readBin(path, "raw", file.size(path))
    if (!identical(after[seq_along(original)], original)) stop("original bytes changed")
    if (requireNamespace("pdftools", quietly = TRUE)) {
      pi <- pdftools::pdf_info(path)
      if (is.null(pi$pages) || pi$pages < 1L) stop("file unreadable after embedding")
      if (!is.null(legend) && !identical(pi$keys$scSidekickLegend, legend)) stop("legend did not round-trip")
    }
    TRUE
  }, error = function(e) FALSE)

  if (isTRUE(ok)) TRUE else restore()
}
