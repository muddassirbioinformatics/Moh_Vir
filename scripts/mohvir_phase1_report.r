#!/usr/bin/Rscript

# ==========================================
# ezVIR.2  Copyright (C) 2017  Tom J. Petty & Francisco Brito
# ==========================================
#
# This file is part of ezVIR.2
#
# Moh_Vir modifications, Copyright (C) 2026 Mohammed Muddassir:
#   - renamed output extension .ezv -> .mohvir (functionality unchanged)
# Licensed under the GNU General Public License v3.0 or later, same as the
# original. See LICENSE and NOTICE.md.
#
# v150229 changes:
# added line to represent threshold for min genome coverage needed to consider virus findings as a relevant  (more than 5%)
# changed titles
#
# makes 2D plot of genome coverage vs depth using dir of PBC.csv files
# -label names are parsed from the file names
# -dot size scaling based on total genome nucleotides covered
# -colored accoring to virus group
# -also plot genome expect size (ring around dot)
# -opt$color_list = color file
# -opt$j = genome file
# -opt$min_coverage = % genome coverage cutoff (below this value are not plotted)
# -opt$outheader = out file header name (e.g. sample-01)
# -opt$legends = don't print legends
# -opt$label_angle = label angle (0-360)
# -opt$label_size = label size

library('optparse')#, lib.loc="/path/R_libs")
library('plyr')#, lib.loc="/path/R_libs")
library('TeachingDemos')#, lib.loc="/path/R_libs")
library('ggplot2')#, lib.loc="/path/R_libs")
library('gridExtra')#, lib.loc="/path/R_libs")
library('grid')
#library('grid')
library('gtable')#, lib.loc="/path/R_libs")
library('zoo')#, lib.loc="/path/R_libs")
library('sp')#, lib.loc="/path/R_libs")
library('maptools')#, lib.loc="/path/R_libs")
#library('RColorBrewer')
suppressMessages(library('maptools'))
suppressMessages(library('zoo'))

### Global ###

RWK = 50          # size of rolling window for depth maximum value
MCL = 100         # minimum covered length (bp), below this, virus not plotted
DBA = 4000        # dot bin size cutoff "A"
DBB = 20000       # dot bin size cutoff "B"
DBC = 40000       # dot bin size cutoff "C"
CTR = 190         # dot color transparency (0 to 255)

PC  = numeric()   # percent covered
DC  = numeric()   # depth of coverage
TNT = numeric()   # total nucleotides covered
TMR = numeric()   # total mapped reads (pileup / read len)
DSC = numeric()   # dot scale factor
DGL = numeric()   # dot genome length ring
GL  = numeric()   # genome lengths of each virus
DCN = character() # dot color name
FN  = character() # file names
LN  = character() # label names (split from file names - short phase-1)
GN  = character() # label names (long genome names for phase-2)
ID  = character() # genome ID

cat('\n\n----------------------------------------\n')
cat('ezVIR2  Copyright (C) 2017  Tom J. Petty & Francisco Brito\n')
cat('----------------------------------------\n')
cat('GNU General Public License\n')
cat('<http://www.gnu.org/licenses/>\n\n')

### FUNCTIONS ###
# function for plotting and number padding (to make nice plot axes)
roundUp <- function(x,to=10)
{
  to*(x%/%to + as.logical(x%%to))
}

# adds transparency to a color
# Define transparency with an integer between 0 and 255
# 0 = transparant, 255 = fully visable
# Works with either color and trans a vector of equal length, or one of the two of length 1.
addTrans <- function(color,trans)
{
  if (length(color)!=length(trans)&!any(c(length(color),length(trans))==1)) stop("Vector lengths not correct")
  if (length(color)==1 & length(trans)>1) color <- rep(color,length(trans))
  if (length(trans)==1 & length(color)>1) trans <- rep(trans,length(color))

  num2hex <- function(x)
  {
    hex <- unlist(strsplit("0123456789ABCDEF",split=""))
    return(paste(hex[(x-x%%16)/16+1],hex[x%%16+1],sep=""))
  }
  rgb <- rbind(col2rgb(color),trans)
  res <- paste("#",apply(apply(rgb,2,num2hex),2,paste,collapse=""),sep="")
  return(res)
}

# create options
option_list <- list(
   make_option(c("-c", "--color_list"),
       help="[required] list of colors per virus group"),
   make_option(c("-v", "--genome_list"),
       help="[required] list of virus genomes"),
   make_option(c("-i", "--bedgraph"),
       help="[required] input bedgraph 'a' file from genome mapping"),
   make_option(c("-o", "--outheader"),
       help="[required] header name for output files"),
   make_option(c("-b", "--blacklist"),
       help="list of virus (shortnames) NOT to plot"),
   make_option(c("-l", "--legends"), action="store_false", default=TRUE,
       help="with this flag, legends are not printed [default=TRUE]"),
   make_option(c("-m", "--min_coverage"), type="integer", default=0,
       help="cutoff for minimum % coverage [default=0]"),
   make_option(c("-s", "--label_size"), type="double", default=1,
       help="size of labels on plot [default=1.0]"),
   make_option(c("-a", "--label_angle"), type="integer", default=0,
       help="angle of data labels on plot"),
   make_option(c("-x", "--xmin"), type="integer", default=0,
       help="min value for x-axis"),
   make_option(c("-y", "--ymax"), type="integer", default=0,
       help="max value for y-axis"),
   make_option(c("-r", "--read_sum"),
       help="[required] sum of the length size of all reads (generated by ezvir2 python module)"),
   make_option(c("-n", "--read_number"),
       help="[required] total length size of all reads (generated by ezvir2 python module)"),
   make_option(c("-p", "--phase2_mode"), action="store_true", default=FALSE,
       help="strain-level output: show each accession individually (phase-2 only)")
)

# load options from command line
opt <- parse_args(OptionParser(option_list = option_list))

# check that color list exists
if (is.null(opt$color_list)) {
    warning('missing color list [flag: -c]')
    q()
}
# check that genome list exists
if (is.null(opt$genome_list)) {
    warning('missing genome list [flag: -v]')
    q()
}
# check that header name exists
if (is.null(opt$outheader)) {
    warning('missing header name for output files [flag: -o]')
    q()
}
# check that directory of .csv was entered
if (is.null(opt$bedgraph)) {
    warning('missing input bedgraph of genome mappings [flag: -i]')
    q()
}
# check that "-m" is reasonable value [0 to 100]
if (opt$min_coverage > 100) {
    warning(paste('--please select % coverage cutoff in range 0 to 100 [flag: -m]\n',
        '--the value entered was: ',opt$min_coverage,'',sep=""))
    q()
}

### load virus GROUP names and COLORS ###
colors <- read.csv(opt$color_list, header=TRUE, sep=",")
genomes <- read.csv(opt$genome_list, header=TRUE, sep=",")

### load blacklist if supplied ###
blacklist = data.frame()
if (!is.null(opt$blacklist)) {
  blacklist <- read.csv(opt$blacklist, header=FALSE, sep=",")
  # remove any whitespace after each name
  blacklist$V1 <- lapply(blacklist$V1, function(x) gsub("\\s","", x))
}

# read length (used to calculate total mapped reads)
readSum=read.table(opt$read_sum)
readNumber=read.table(opt$read_number)
RL  = data.matrix(readSum/readNumber)

# give column names to genome list
colnames(genomes) <- c("gid","gname","vgroup","shortname")

# get rid of starting ">" in genome name just in case
genomes$gid = gsub('>', '', genomes$gid)
# strip RefSeq version suffix for robust matching (e.g. NC_003977.1 matches NC_003977.2)
genomes$gid_base <- sub("\\.[0-9]+$", "", genomes$gid)

### merge GROUP names and COLORS (add corresponding color column) ###
genomes$gcolor <- colors$colorname[match(genomes$vgroup,colors$v_grp)]

### read the bedgraph input, calculate metrics, make plot ###
data <- read.csv(opt$bedgraph, header=FALSE, sep="")
colnames(data) <- c("genome","istart","istop","coverage")

# split result file into one vector per genome
results = split(data, data$genome)

# gather and make data for each record (each genome)
for (rec in results) {
  genome_id = rec$genome[1]
  genome_len = max(rec$istop) # get length of the genome
  #print(genome_len)

  # Per-base coverage vector — vectorized fill from BEDGraph intervals.
  # Replaces the original while-loop expansion which is too slow for genomes > 100kb.
  mat_cov <- integer(genome_len)
  for(i in seq_len(nrow(rec))) {
    s <- rec$istart[i] + 1L   # BEDGraph 0-based start → 1-based index
    e <- rec$istop[i]           # 0-based exclusive end = 1-based inclusive end
    if (e >= s && e <= genome_len) {
      mat_cov[s:e] <- rec$coverage[i]
    }
  }

  ### calculate how much of genome is covered ###
  naked   = sum(mat_cov == 0L)
  covered = genome_len - naked
  percent_covered = (covered / genome_len) * 100
  pc_decimal = (covered / genome_len)
  mapped_reads = floor(sum(mat_cov) / RL)

  ### get depth as maximum of rolling window of size k ###
  if (genome_len >= RWK) {
    win_depth <- max(rollmean(mat_cov, RWK))
  } else {
    win_depth <- max(mat_cov)
  }


  # plot only those above the % genome covereage cutoff value AND
  # with more than MCL - minimum covered length nucleotides
  if ((percent_covered >= opt$min_coverage) & covered >= MCL ) {

    ### get short and long label using this genome name ###
    # need to split the name strings in order to do intersect:
    # "ENA|AB025946|AB025946.2_Torque_teno_virus_19_DNA,_complete_genome,_isolate:_TTV_SANBAN._[31-MAY-2013]"
    # to this: "ENA|AB025946|AB025946.2"
    # UPDATE SEPTEMBER 2016:
    # NOW IT NEEDS TO BE DIVIDED BY COMMAS.
    gen_desc = toString(genome_id)
    gen_desc_str = strsplit(gen_desc, "_", fixed=TRUE)
    gen_desc_id  = gen_desc_str[[1]][1]
    if(gen_desc_id == "NC" | gen_desc_id == "AC"){
        gen_desc_id = paste(gen_desc_id,"_",gen_desc_str[[1]][2],sep="")}
    gen_desc_id_base <- sub("\\.[0-9]+$", "", gen_desc_id)
    intersect = match(gen_desc_id_base, genomes$gid_base)

    ### resolve label/color ###
    # In phase2_mode, each accession gets its own row (no family grouping).
    # In phase1 mode, group by shortname from GENOMES database.
    if (!is.na(intersect) && !is.na(genomes[intersect,"shortname"])) {
      gname  <- toString(genomes[intersect,"gname"])
      cn     <- toString(genomes[intersect,"gcolor"])
      if (is.na(genomes[intersect,"gcolor"])) cn <- "black"
      if (isTRUE(opt$phase2_mode)) {
        sname <- gen_desc_id         # accession → unique row per strain
      } else {
        sname <- toString(genomes[intersect,"shortname"])
      }
    } else {
      sname  <- gen_desc_id          # use accession as short label
      gname  <- toString(genome_id)  # use full sequence header as long name
      cn     <- "black"
    }

    ### update vectors ###
    PC  = c(PC, percent_covered)
    DC  = c(DC, win_depth)
    GL  = c(GL, genome_len)
    TNT = c(TNT, covered)
    TMR = c(TMR, mapped_reads)

    # scale the colored dot size according to total covered nucleotides
    if (covered < DBA) {
      DSC = c(DSC, 1)
    } else if (covered >= DBA & covered < DBB) {
      DSC = c(DSC, 2)
    } else if (covered >= DBB & covered < DBC) {
      DSC = c(DSC, 3)
    } else {
      DSC = c(DSC, 4)
    }

    # scale the genome length dot size according to genome length
    if (genome_len < DBA) {
      DGL = c(DGL, 1)
    } else if (genome_len >= DBA & genome_len < DBB) {
      DGL = c(DGL, 2)
    } else if (genome_len >= DBB & genome_len < DBC) {
      DGL = c(DGL, 3)
    } else {
      DGL = c(DGL, 4)
    }

    DCN = c(DCN, cn)
    LN  = c(LN, sname)
    GN  = c(GN, gname)
    ID  = c(ID, toString(gen_desc_id))
    print(paste0('detected : ', gname))

  } # end if percent_covered > input value
}



### merge all data ###
all_recs = data.frame(cbind(LN, GN, ID, DCN, DSC, PC, DC, TNT, GL, DGL, TMR))

# if there were no virus with % genome coverage above specified "-m"
# quit nicely, there is nothing to plot!
if (nrow(all_recs) < 1) {
    warning(paste("--No genomes with more than ", opt$min_coverage ," % genome coverage\n",
                  "--Consider lowering the value of '-m'", sep=""))
    q()
}


### turn labels, names into strings ###
all_recs$ID <- as.character(all_recs$ID)
all_recs$LN <- as.character(all_recs$LN)
all_recs$DCN <- as.character(all_recs$DCN)

### convert from factors to real numbers ###
all_recs$PC <- as.numeric(as.character(all_recs$PC))
all_recs$DC <- as.numeric(as.character(all_recs$DC))
all_recs$DSC <- as.numeric(as.character(all_recs$DSC))
all_recs$TNT <- as.numeric(as.character(all_recs$TNT))
all_recs$GL <- as.numeric(as.character(all_recs$GL))
all_recs$DGL <- as.numeric(as.character(all_recs$DGL))
all_recs$TMR <- as.numeric(as.character(all_recs$TMR))

### get unique label names ###
# get a unique list of all short label names
unq_recs <- all_recs[!duplicated(all_recs$LN),]
# store only the unique label names for next step
unq_ln <- unq_recs$LN

### foreach unique (plot best of each family) ###
# store values for plotting (plot values)
pv <- data.frame() # records that will be plotted
bg <- data.frame() # best genomes for all families, even blacklisted


#----------------PHASE-1 ONLY------------------------------------

# get the best for each shortname
# 1) get the best depth of coverage then
# 2) get the best TNT (if multiple genomes have same depth
tt = ddply(all_recs,.(LN),function(DF) {res <- DF[which.max(DF$PC),]
                    res[which.max(res$TNT),]})

# add best genome for each unique label name
for (uln in unq_ln) {
    # update "all best genomes"
    bg = rbind(bg, subset(tt, LN == uln))

    # don't consider this virus if it's on the blacklist
    if ((nrow(blacklist) > 0) & (uln %in% blacklist$V1)) {
        warning(paste("Did not plot blacklisted virus: ", uln,"", sep=""))
    }
    else {
        pv = rbind(pv, subset(tt, LN == uln))
    } # end "if this virus is not on blacklist"
}
#----------------PHASE-1 ONLY------------------------------------

# turn labels, names into strings
colors$v_grp <- as.character(colors$v_grp)
colors$colorname <- as.character(colors$colorname)

# get the color list in alphabetical order (for printing legend on plot)
order.colors <- order(colors$v_grp)
colors <- colors[order.colors, ]

# add "other case" and padding to bottom of list
colors <- rbind(colors, c("Other","black"))
colors <- rbind(colors, c("padding","white"))

### make the plots ###
#covinfo = paste("cut-", opt$min_coverage, sep="")
filename = paste(opt$outheader, "p1-plot", sep = ".")

#if blacklist was used, add 'BL' to filename
if (!is.null(opt$blacklist)) {
   #filename = paste(filename, covinfo, "BL", sep = ".")
    filename = paste(filename, "BL", sep = ".")
}

#if y-axis cut was used, add 'Y' to filename
# (opt$ymax defaults to 0, not NULL, so this must match the truthy check
#  at the actual y-axis-override site below, not an is.null() check, or
#  the suffix gets appended on every run even when -y was never passed)
if (opt$ymax) {
    filename = paste(filename, "ymax", opt$ymax, sep = ".")
}

filename = paste(filename, "pdf", sep = ".")
#print(filename)


pdf(filename)
par(oma=c(1.5,0,0,0))
ylabel = paste("max coverage depth [",RWK, " bp window]", sep = "")

### gray genome size rings ###
# first, plot color dots to show coverage for each point
##plot(pv$PC, pv$DC, xlab="", ylab=ylabel,
##    abline(h = 0, v = 100, lty = 2, col = "gray60"),
##     xlim=c(opt$xmin,opt$xmax) ,ylim=c(0, roundUp(max(pv$DC))),
##     xaxt="n", pch=19, cex=pv$DSC, col=addTrans(pv$DCN,CTR))

# second, add the "genome expect size" rings (around dots)
##points(pv$PC, pv$DC, pch=1, lwd=1, cex=pv$DGL, col="gray")

# set axis limits if provided
# defaults:
xs=c(0, 150)
ys=c() # will automatically adjust y-axis to highest coverage value
ynote=""

# if x-min was defined, adjust axis accordingly
if (opt$xmin) {
  xs=c(opt$xmin, 150)
}

# if y-max was defined, adjust axis accordingly
if (opt$ymax) {
  ys=c(0, opt$ymax)
  ynote=paste(", y-max : ", toString(opt$ymax), sep = "")
}


tailend=as.character(lapply(strsplit(as.character(opt$outheader), split="/"), tail, n=1))
phase = lapply(strsplit(as.character(opt$outheader), split="/"), tail, n=3)
phase=phase[[1]][1]

title = paste("Pool " , tailend)
subtitle = paste(phase," | viruses with >", opt$min_coverage, "% genome coverage", ynote, sep = " ")

#df.plot = ggplot(data=pv, aes(PC, DC, label=pv$LN)) +
#geom_point(size=3*(pv$DGL), color=pv$DCN, shape=1) +
#coord_cartesian(xlim=xs, ylim=ys) + scale_x_continuous(breaks=seq(0, 100, 10))  + # Ticks from 0-100, every 10
#geom_point(size=3*(pv$DSC), color=pv$DCN, shape=16, alpha=0.5) +
#geom_text(data=pv, aes(pv$PC+pv$DGL, DC, label=pv$LN, group=NULL), hjust=-0.1, vjust=0.5, size=3, color=pv$DCN) +
#xlab("Genome Coverage (%)") +
#ylab("Coverage Depth (max of 50 bp window)") +
#ggtitle(bquote(atop(.(title), atop(italic(.(subtitle)), "")))) +
#theme(plot.title = element_text(lineheight=.8, face="bold", size = 8)) + geom_vline(xintercept = 5, colour="red", linetype = "longdash")

#gA = ggplotGrob(df.plot)

#grid.arrange(gA, ncol=1, heights=c(10))

# In phase-2, display full genome name (GN) so each strain is individually labelled.
# In phase-1, display short group name (LN) as usual.
if (isTRUE(opt$phase2_mode)) {
  pv.sub = subset(pv, select = c(GN, PC, DC, TMR, TNT, GL, ID))
} else {
  pv.sub = subset(pv, select = c(LN, PC, DC, TMR, TNT, GL, ID))
}

grid.newpage()


#----------
print("---BEFORE SORT---")
print(pv.sub)

## reorder table
pv.sub = pv.sub[with(pv.sub, order(-PC, -DC)), ]

## format numbers
pv.sub$PC <- round(as.numeric(as.character(pv.sub$PC)), 2)
pv.sub$DC <- round(as.numeric(as.character(pv.sub$DC)), 0)

print("---AFTER SORT---")
print(pv.sub)


tt <- tableGrob(pv.sub, rows=NULL,
               cols=c('virus', '% coverage', 'depth', 'mapped reads','covered (bp)','genome (bp)', 'genome ID'),
               theme=ttheme_default(
                   colhead=list(fg_params=list(col="black", cex=0.50, fontface="bold")),
                   core=list(fg_params=list(col="black", cex=0.45))
               ))
grid.draw(tt)

dev.off()

#
#color=addTrans(pv$DCN,CTR)
#

# write values from the points on plot to a table
write.table(pv,file=paste(filename, "values.txt", sep = "_"), sep = ',', row.names=pv$LN, col.names=NA)

# write BEST genomes names file for use in CC-analysis
bestinfo = bg[,c("ID","GN","LN", "DC", "DCN")]
write.table(bestinfo,file=paste(opt$outheader, "BEST-GENOMES.mohvir",sep = "_"), sep = ',', row.names=FALSE, quote=FALSE)

# write all_recs for CC-analysis later
# don't need to write all the dot scaling info
# keep the dot color, can be used in plotting
#  ID  = Genome ID
#  GN  = Genome Name
#  LN  = Label Name
#  GL  = Genome Length
#  PC  = Percent Coverage
#  TNT = Total NT (nucleotides) of the genome that are covered (bp)
#  DC  = Depth of Coverage
#  DCN = Dot Color Name
allinfo = all_recs[,c("ID", "GN", "LN", "GL", "PC", "TNT", "DC", "DCN")]
write.table(allinfo,file=paste(opt$outheader, "ALL-RESULTS.mohvir", sep = "_"), sep = ',', row.names=FALSE, quote=FALSE)
