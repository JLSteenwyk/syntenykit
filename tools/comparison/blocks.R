# Run external functions in a fresh benchmark working directory.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1)
args <- commandArgs(trailingOnly=TRUE)
source(args[1])
source(args[2])
# Capture the exact intermediate file before the GENESPACE wrapper cleans up.
system2 <- function(command, args, ...) {
    result <- base::system2(command, args, ...)
    prefix <- tail(strsplit(args," ",fixed=TRUE)[[1]],1)
    stopifnot(file.copy(paste0(prefix,".collinearity"),"run.collinearity"))
    result
}
genespace <- run_mcscanx(fread("hits.tsv"),5L,25L,".",args[3])
genes <- tstrsplit(names(genespace)," ",fixed=TRUE)
out <- data.table(block=unname(genespace)-1, a=genes[[1]], b=genes[[2]])
fwrite(out,"wrapper.tsv",sep="\t",col.names=FALSE)
raw <- edges_from_collinearity("run.collinearity")
raw$Anchor2 <- sub("xxxx$","",raw$Anchor2)
fwrite(raw,"edges.tsv",sep="\t",col.names=FALSE)
