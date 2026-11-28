#!/usr/bin/Rscript
# Moh_Vir — per-strain coverage depth histogram PDFs.
#
# Copyright (C) 2026 Mohammed Muddassir
# Adapted from ezVIR2 (https://gitlab.com/ezlab/ezvir2), originally
# Copyright (C) 2015 Tom J. Petty & Francisco Brito (Zdobnov lab).
# Licensed under the GNU General Public License v3.0 or later.
# See LICENSE and NOTICE.md for details of what changed.
#
# Makes per-strain coverage depth histogram PDFs from per-base CSV files.
# Called automatically by phase2_module.py after BGA-to-CSV conversion.

library(ggplot2)
library(plyr)
library(optparse)

option_list <- list(
   make_option(c("-d", "--directory"),
       help="directory containing per-base .csv files"))

opt = parse_args(OptionParser(option_list = option_list))

if (is.null(opt$directory)) {
    warning('missing input directory [flag: -d]')
    q()
}

folder=opt$directory
setwd(folder)

FN = list.files(pattern="*.csv", full.names=TRUE)
ALPHA = 0.6

for(file in FN){
if (file.size(file) == 0) next
genome_name=file
data = read.table(genome_name, header=F, sep="\t")
colnames(data) <- c("genome","pos","coverage")
depth <- mean(data[,"coverage"])
this_genome = toString(data$genome[1])
print(this_genome)

genome_len = max(data$pos)
naked = sum(data$coverage == 0)
covered = genome_len - naked
percent_covered = (covered / genome_len) * 100

t1 = format(Sys.Date(), format="%B %d, %Y")
t2 = format(Sys.time(), format="%I:%M %p")
name = strsplit(genome_name, ".csv")
cleanname = gsub("_", " ", name)
cleanname = gsub("./", "", cleanname)

pdf(paste(cleanname,".pdf", sep=""), onefile=TRUE, width=10, height=5)
plot.title = paste("reads mapped to:", cleanname, sep=" ")
plot.subtitle = paste("genome: ",gsub("_", " ",this_genome),",", t1, "at", t2, sep=" ")
tit = bquote(atop(.(plot.title), atop(.(plot.subtitle), "")))

x.upper = paste("coverage: ", as.integer(percent_covered), "%", sep="")
x.lower = paste("genome length: ", genome_len,
                " bp | average depth: ", as.integer(depth),
                " | tot covered bp: ", as.integer(covered), sep="")
xinfo = bquote(atop(.(x.upper), atop(italic(.(x.lower)), "")))

data$coverage <- replace(data$coverage, length(data$coverage), 0)
print(ggplot(data, aes(x=pos, ymin=0, ymax=coverage)) +
    geom_ribbon(color="black", fill="#CC7A00", alpha=ALPHA) +
    labs(title=tit) +
    theme(plot.title=element_text(size=rel(1.2), colour="black")) +
    xlab(xinfo) + theme(axis.title.x=element_text(size=rel(1.2))) +
    ylab("depth") + theme(axis.title.y=element_text(size=rel(1.2)))
    )

dev.off()
}
