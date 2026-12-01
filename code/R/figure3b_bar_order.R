# Recover the displayed order of the seeded training sample from the vector
# rectangles in manuscript Figure 3B. Each sampled cell is used exactly once.
figure3b_bar_order <- function(sample, lineages, pdf = "figures/final-selected/Figure 3/3B.pdf") {
  bytes <- readBin(pdf, "raw", file.info(pdf)$size)
  # In this R graphics PDF the first stream contains the single plotted page.
  start <- grepRaw("stream\n", bytes, fixed = TRUE) + 7L
  end <- grepRaw("endstream", bytes, fixed = TRUE) - 1L
  lines <- strsplit(rawToChar(memDecompress(bytes[start:end], "gzip")), "\n", fixed = TRUE)[[1]]
  gp_colors <- c("1.000 0.078 0.576 scn" = "GP68", "0.000 0.749 1.000 scn" = "GP22",
                 "0.400 0.804 0.000 scn" = "GP3", "1.000 0.725 0.059 scn" = "GP30",
                 "0.600 0.196 0.800 scn" = "GP29", "0.933 0.463 0.000 scn" = "GP58")
  colors <- which(endsWith(lines, " scn"))
  rectangles <- which(endsWith(lines, " re") & c(lines[-1] == " f", FALSE))
  heights <- as.numeric(sub("^.* ([0-9.]+) re$", "\\1", lines[rectangles]))
  blocks <- split(heights, findInterval(rectangles, colors))
  sizes <- as.integer(table(factor(sample$lineage, levels = lineages)))
  blocks <- blocks[lengths(blocks) %in% sizes]
  names(blocks) <- gp_colors[lines[colors[as.integer(names(blocks))]]]
  by_gp <- split(unname(blocks), names(blocks))
  stopifnot(setequal(names(by_gp), unname(gp_colors)),
            all(vapply(by_gp, function(b) identical(lengths(b), sizes), logical(1))))

  order <- lapply(seq_along(lineages), function(j) {
    cells <- which(sample$lineage == lineages[j])
    drawn <- do.call(cbind, lapply(by_gp, "[[", j))
    raw <- as.matrix(sample[cells, names(by_gp), drop = FALSE])
    scaled <- raw * (sum(drawn) / sum(raw))
    match <- as.integer(RANN::nn2(scaled, drawn, k = 1)$nn.idx)
    if (anyDuplicated(match)) {
      # Enforce a one-to-one minimum-distance match when PDF rounding creates ties.
      cost <- outer(rowSums(drawn^2), rowSums(scaled^2), "+") - 2 * tcrossprod(drawn, scaled)
      match <- as.integer(clue::solve_LSAP(pmax(cost, 0)))
    }
    scale <- sum(drawn * raw[match, ]) / sum(raw^2)
    stopifnot(max(abs(drawn - scale * raw[match, ])) < 0.006)
    cells[match]
  })
  index <- unlist(order, use.names = FALSE)
  stopifnot(identical(sort(index), seq_len(nrow(sample))))
  index
}
