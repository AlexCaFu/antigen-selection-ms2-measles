## Base R reimplementation of every headline quantity of the measles pilot.
## Rows are keyed on the start column, never on their position in the response,
## because the service returns them in score order.
## Paths resolve against this script's own location, so the script runs from any
## working directory and against the deposited layout. Bare relative paths were
## a defect: esm_scores.json sits in esm_arm/, not at the deposit root.
ROOT <- local({
  a <- commandArgs(trailingOnly = FALSE)
  f <- sub("^--file=", "", a[grep("^--file=", a)])
  if (length(f)) normalizePath(file.path(dirname(f[1]), "..")) else normalizePath(".")
})
fpath <- function(...) file.path(ROOT, ...)

## D69. The deposited output recorded no R version or platform, so a reader could not
## tell which interpreter produced it, nor whether a later rerun used the same one.
cat(sprintf("== %s on %s\n", R.version.string, R.version$platform))

read_rec <- function(path) {
  s <- paste(readLines(path, warn = FALSE), collapse = "")
  k <- '"response_body": "'; i <- regexpr(k, s, fixed = TRUE)
  b <- substring(s, i + nchar(k)); b <- substring(b, 1, nchar(b) - 2)
  b <- gsub('\\\\n', '\n', b); b <- gsub('\\\\t', '\t', b)
  g <- function(nm){k2<-paste0('"',nm,'": "');i2<-regexpr(k2,s,fixed=TRUE);r<-substring(s,i2+nchar(k2));substring(r,1,regexpr('"',r,fixed=TRUE)-1)}
  list(allele=g("allele_requested"), sha=g("sequence_sha256"), body=b)
}
parse_one <- function(r, want_len, rank_col) {
  ln <- strsplit(r$body,"\n",fixed=TRUE)[[1]]
  hdr <- strsplit(ln[1],"\t",fixed=TRUE)[[1]]
  if (!identical(hdr[1],"allele")) return(NULL)
  iS<-match("start",hdr); iL<-match("length",hdr); iP<-match(rank_col,hdr); iR<-match("score",hdr)
  rows <- strsplit(ln[-1],"\t",fixed=TRUE)
  rows <- rows[vapply(rows,length,integer(1))==length(hdr)]
  rows <- rows[vapply(rows,function(x) x[iL]==want_len, logical(1))]
  st <- as.integer(vapply(rows,`[`,character(1),iS)); o <- order(st)
  list(start=st[o], pct=as.numeric(vapply(rows,`[`,character(1),iP))[o],
       raw=vapply(rows,`[`,character(1),iR)[o])
}
jc <- function(a,b){u<-length(union(a,b)); if(u==0) 1 else length(intersect(a,b))/u}
seltop <- function(v,k=20L){cut<-sort(v)[k]; as.integer(names(v)[v<=cut])}
cjson <- paste(readLines(fpath("measles_consensus.json"),warn=FALSE),collapse="")
shas <- substring(regmatches(cjson,gregexpr('"sha256": "[0-9a-f]{64}"',cjson))[[1]],12,75)
SH <- c(H=shas[1], F=shas[2])

arm <- function(dir, want_len, rank_col, cnt_thr, thrs, label) {
  recs <- lapply(list.files(dir,full.names=TRUE), read_rec)
  cat(sprintf("== %s\n", label))
  for (pr in c("H","F")) {
    sub <- Filter(function(r) r$sha==SH[[pr]], recs)
    if (!length(sub)) next
    P <- list()
    for (r in sub) { p <- parse_one(r, want_len, rank_col); if(!is.null(p)) P[[r$allele]] <- p }
    starts <- P[[1]]$start
    dp <- vapply(P, function(x) length(unique(x$pct))/length(x$pct), numeric(1))
    dr <- vapply(P, function(x) length(unique(x$raw))/length(x$raw), numeric(1))
    M <- do.call(cbind, lapply(P, function(x) x$pct)); rownames(M) <- starts
    ag <- list(min=apply(M,1,min), median=apply(M,1,median),
               count=-apply(M,1,function(r) sum(r<cnt_thr)))
    sel <- lapply(ag, seltop)
    aj <- combn(3,2,function(p) jc(sel[[p[1]]],sel[[p[2]]]))
    v <- ag$min; ts <- lapply(thrs, function(t) as.integer(names(v)[v<t]))
    tj <- combn(length(ts),2,function(p) jc(ts[[p[1]]],ts[[p[2]]]))
    cat(sprintf("   %s n_win=%d n_all=%d  distinct_pct=%.4f  distinct_raw=%.4f  aggJ=%.4f  thrJ=%.4f\n",
        pr, length(starts), length(P), median(dp), median(dr), median(aj), median(tj)))
  }
}
arm(fpath("cache"),"9","percentile_rank",2.0,c(0.5,1.0,2.0,10.0),"class I  netmhcpan_el-4.1  w9")
arm(fpath("cache2"),"15","rank",10.0,c(1.0,2.0,10.0,20.0),"class II netmhciipan_el-4.3 w15")

## input sampling axis, class I, analyst configuration held fixed
cat("== input sampling axis (class I, min aggregation, k=20)\n")
sj <- paste(readLines(fpath("sampled_sequences.json"),warn=FALSE),collapse="")
recs <- lapply(list.files(fpath("cache"),full.names=TRUE), read_rec)
for (pr in c("H","F")) {
  blk <- regmatches(sj, regexpr(paste0('"',pr,'": \\{.*?\\]\\}'), sj))
  shal <- unique(substring(regmatches(blk,gregexpr('"sha256": "[0-9a-f]{64}"',blk))[[1]],12,75))
  sels <- list()
  for (s in shal) {
    sub <- Filter(function(r) r$sha==s, recs); if (length(sub)<27) next
    P <- list(); for (r in sub) { p<-parse_one(r,"9","percentile_rank"); if(!is.null(p)) P[[r$allele]]<-p }
    M <- do.call(cbind, lapply(P,function(x) x$pct)); rownames(M) <- P[[1]]$start
    sels[[s]] <- seltop(apply(M,1,min))
  }
  js <- combn(length(sels),2,function(p) jc(sels[[p[1]]],sels[[p[2]]]))
  cat(sprintf("   %s distinct sequences=%d  median pairwise J=%.4f  min=%.4f  max=%.4f\n",
      pr, length(sels), median(js), min(js), max(js)))
}

## input sampling axis, class II. A separate variable name is used for the
## per-allele table, because a top level assignment to P destroyed the path
## helper of the same name on 26 December; see D6.
cat("== input sampling axis (class II, min aggregation, k=20)\n")
recs2 <- lapply(list.files(fpath("cache2"),full.names=TRUE), read_rec)
for (pr in c("H","F")) {
  blk <- regmatches(sj, regexpr(paste0('"',pr,'": \\{.*?\\]\\}'), sj))
  shal <- unique(substring(regmatches(blk,gregexpr('"sha256": "[0-9a-f]{64}"',blk))[[1]],12,75))
  sels <- list()
  for (s in shal) {
    sub <- Filter(function(r) r$sha==s, recs2); if (length(sub)<27) next
    Q <- list(); for (r in sub) { q<-parse_one(r,"15","rank"); if(!is.null(q)) Q[[r$allele]]<-q }
    M <- do.call(cbind, lapply(Q,function(x) x$pct)); rownames(M) <- Q[[1]]$start
    sels[[s]] <- seltop(apply(M,1,min))
  }
  js <- combn(length(sels),2,function(z) jc(sels[[z[1]]],sels[[z[2]]]))
  cat(sprintf("   %s distinct sequences=%d  median pairwise J=%.4f  min=%.4f  max=%.4f\n",
      pr, length(sels), median(js), min(js), max(js)))
}

## ESM-2 arm
## D61. This header was renamed from "wild-type marginal", which section 2.3 of the
## manuscript establishes the quantity is not. R is not installed on the machine where
## the repair was made, so R/r_verification_output.txt still carries the old header on
## its line 13. The deposited output is evidence of the run that produced it and is not
## edited by hand (see D51); it will carry the new header the next time this script is
## run where R is available. No value is affected: the header is a label.
cat("== ESM-2 mean log probability of the observed residue, window 9 mean\n")
es <- paste(readLines(fpath("esm_arm","esm_scores.json"),warn=FALSE),collapse="")
ORDER <- c("esm2_t6_8M_UR50D","esm2_t12_35M_UR50D","esm2_t30_150M_UR50D","esm2_t33_650M_UR50D")
for (pr in c("H","F")) {
  sels <- list(); dfr <- numeric(0)
  for (rp in ORDER) {
    key <- paste0('"', rp, '|', pr, '": {')
    i <- regexpr(key, es, fixed=TRUE); rest <- substring(es, i+nchar(key))
    k2 <- '"per_residue_full33": ['; i2 <- regexpr(k2, rest, fixed=TRUE)
    arr <- substring(rest, i2+nchar(k2)); arr <- substring(arr, 1, regexpr("]", arr, fixed=TRUE)-1)
    x <- as.numeric(strsplit(arr, ",", fixed=TRUE)[[1]])
    w <- vapply(seq_len(length(x)-8L), function(j) mean(x[j:(j+8L)]), numeric(1))
    names(w) <- seq_along(w)
    dfr <- c(dfr, length(unique(w))/length(w))
    cut <- sort(w, decreasing=TRUE)[20]
    sels[[rp]] <- as.integer(names(w)[w>=cut])
  }
  mj <- combn(4,2,function(p) jc(sels[[p[1]]],sels[[p[2]]]))
  cat(sprintf("   %s distinct window-score fraction=%.4f (all four)  model-size median J=%.4f  min=%.4f  max=%.4f\n",
      pr, median(dfr), median(mj), min(mj), max(mj)))
}

## ---------------------------------------------------------------------------
## External validity of the class II scores against curated IEDB labels.
## Resolution and accuracy are different quantities and are reported together.
## AUC is the tie-aware Mann-Whitney form: the probability that an
## experimentally positive window outranks an experimentally negative one, with
## ties taking half credit, so a score that ties every window returns 0.5.
## Orientation: lower is better for a percentile rank; the ESM-2 arm is negated
## so that a higher mean log probability counts as selected, matching the
## convention used by the model-size axis above.
cat("\n== external validity, class II, tie-aware AUC\n")
lab <- read.delim(fpath("iedb_epitopes","classII_external_labels.tsv"), stringsAsFactors = FALSE)

auc_ta <- function(sc, pos, neg) {
  a <- sc[as.character(pos)]; b <- sc[as.character(neg)]
  a <- a[!is.na(a)]; b <- b[!is.na(b)]
  n <- 0; for (x in a) n <- n + sum(x < b) + 0.5 * sum(x == b)
  n / (length(a) * length(b))
}
## The percentile rule is stated explicitly and matches the Python side exactly:
## the sorted resample at index floor(0.025 B) + 1 and floor(0.975 B) + 1. Only
## the random number generator differs between the two implementations, so the
## interval bounds agree within Monte Carlo error and not to the last digit,
## while the point estimate is deterministic and must agree exactly.
boot_ci <- function(sc, pos, neg, B = 2000L, seed = 42L) {
  set.seed(seed); v <- numeric(B)
  for (i in seq_len(B)) v[i] <- auc_ta(sc, sample(pos, replace = TRUE), sample(neg, replace = TRUE))
  sv <- sort(v); c(sv[floor(0.025 * B) + 1L], sv[floor(0.975 * B) + 1L])
}

esm <- paste(readLines(fpath("esm_arm","esm_scores.json"), warn = FALSE), collapse = "")
esm_vec <- function(model, prot) {
  k <- paste0('"', model, '|', prot, '": {'); i <- regexpr(k, esm, fixed = TRUE)
  seg <- substring(esm, i + nchar(k))
  k2 <- '"per_residue_full33": ['; j <- regexpr(k2, seg, fixed = TRUE)
  seg2 <- substring(seg, j + nchar(k2)); seg2 <- substring(seg2, 1, regexpr(']', seg2, fixed = TRUE) - 1)
  as.numeric(strsplit(seg2, ",")[[1]])
}

## The cache is read once and filtered per protein. The consensus digest comes
## from SH, derived from measles_consensus.json at the top of this script, and is
## not written here as a literal: an external identifier restated by hand is the
## first defect class this project audits for.
ev_recs <- lapply(list.files(fpath("cache2"), full.names = TRUE, pattern = "\\.json$"), read_rec)
for (pr in c("H", "F")) {
  sha <- SH[[pr]]
  P <- list()
  for (r in ev_recs) { if (identical(r$sha, sha)) {
    p <- parse_one(r, "15", "rank"); if (!is.null(p)) P[[r$allele]] <- p } }
  alleles <- sort(names(P))
  starts <- Reduce(intersect, lapply(P[alleles], function(z) z$start))
  M <- sapply(alleles, function(a) { z <- P[[a]]; z$pct[match(starts, z$start)] })
  rownames(M) <- as.character(starts)
  sub <- lab[lab$protein == pr, ]
  pos <- sub$start[sub$unambiguous == "pos"]; neg <- sub$start[sub$unambiguous == "neg"]
  cat(sprintf("   %s: %d positive, %d negative labelled windows\n", pr, length(pos), length(neg)))
  cand <- list("min percentile rank" = apply(M, 1, min),
               "median percentile rank" = apply(M, 1, median),
               "count below rank 10" = -apply(M, 1, function(r) sum(r < 10.0)))
  for (m in c("esm2_t6_8M_UR50D", "esm2_t12_35M_UR50D", "esm2_t30_150M_UR50D", "esm2_t33_650M_UR50D")) {
    x <- esm_vec(m, pr)
    w <- vapply(starts, function(s) -mean(x[s:(s + 14L)]), numeric(1))
    names(w) <- as.character(starts)
    cand[[paste0("ESM-2 ", strsplit(m, "_")[[1]][2], " w15 mean")]] <- w
  }
  for (nm in names(cand)) {
    sc <- cand[[nm]]
    res <- length(unique(sc)) / length(sc)
    a <- auc_ta(sc, pos, neg); ci <- boot_ci(sc, pos, neg)
    cat(sprintf("   %-34s resolution %.4f  AUC %.4f  95%% CI %.4f to %.4f\n", nm, res, a, ci[1], ci[2]))
  }
}
