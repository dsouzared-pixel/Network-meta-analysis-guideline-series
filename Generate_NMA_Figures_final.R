# Supplementary R code: four hypothetical chronic pain NMA figures
# All data are synthetic; not for clinical decisions.

# Run from the directory containing Hypothetical_Chronic_Pain_NMA.xlsx.
# install.packages(c('readxl', 'meta', 'netmeta', 'ggplot2', 'patchwork', 'scales'))
library(readxl)
library(meta)
library(netmeta)
library(ggplot2)
library(patchwork)
out <- 'NMA_figures_'
dir.create(out, showWarnings = FALSE)
export <- function(p, name, width, height) {
  ggsave(file.path(out,paste0(name,'.pdf')), p, width=width,height=height,bg='white')
  ggsave(file.path(out,paste0(name,'.png')), p, width=width,height=height,dpi=600,bg='white')
  ggsave(file.path(out,paste0(name,'.tiff')), p, width=width,height=height,dpi=600,bg='white',compression='lzw')
}


# 1. Import either original workbook layout.
input <- 'Hypothetical_Chronic_Pain_NMA.xlsx'
header <- read_excel(input, sheet='Arm_Level_Data', col_names=FALSE, n_max=3)
header_row <- which(header[[1]] == 'study_id')
stopifnot(length(header_row) == 1L)
dat <- read_excel(input, sheet='Arm_Level_Data', skip=header_row-1L)
dat <- subset(dat, !is.na(study_id) & followup_months == 6)
stopifnot(all(dat$n_analyzed > 0), all(dat$sd_6m_nrs > 0), !anyDuplicated(dat[c('study_id','treatment')]))
fit <- function(d, treatment_column='treatment') {
  d$trt <- d[[treatment_column]]
  pw <- meta::pairwise(treat=trt, n=n_analyzed, mean=mean_6m_nrs,
                       sd=sd_6m_nrs, studlab=study_id, data=d, sm='MD')
  netmeta::netmeta(TE,seTE,treat1,treat2,studlab,data=pw,sm='MD',
                   common=FALSE,random=TRUE,method.tau='REML',
                   reference.group='CMM',small.values='desirable')
}
nma <- fit(dat)


# 2. Rankograms and rank-probability matrix (all seven treatments).
set.seed(2026)
rg <- netmeta::rankogram(nma,nsim=100000,common=FALSE,random=TRUE)
ps <- netmeta::netrank(nma,small.values='desirable')$ranking.random
m <- rg$ranking.matrix.random
stopifnot(all(abs(rowSums(m)-1)<1e-6))
ord <- names(sort(ps,decreasing=TRUE)); m <- m[ord,,drop=FALSE]
write.csv(cbind(P_score=ps[ord],m),file.path(out,'rank_probabilities.csv'))
rd <- as.data.frame(as.table(m)); names(rd) <- c('treatment','rank','prob')
rd$rank <- rep(seq_len(ncol(m)),each=nrow(m))
headers <- setNames(sprintf('%s\nP-score = %.2f',ord,ps[ord]),ord)
rd$panel <- factor(headers[as.character(rd$treatment)],levels=headers[ord])
rd$row <- factor(sprintf('%s  |  P-score %.2f',rd$treatment,ps[as.character(rd$treatment)]),
                 levels=rev(sprintf('%s  |  P-score %.2f',ord,ps[ord])))
a <- ggplot(rd,aes(rank,prob))+geom_col(fill='#3D5863',width=.8)+
  geom_text(data=subset(rd,prob>=.01),aes(label=sprintf('%.0f%%',100*prob)),vjust=-.3,size=3)+
  facet_wrap(~panel,ncol=4)+scale_x_continuous(breaks=1:ncol(m))+
  scale_y_continuous(labels=scales::label_percent(),limits=c(0,1.12),breaks=seq(0,1,.25))+
  labs(title='A. Rankograms',x='Possible rank',y='Probability')+theme_bw(base_size=11)+
  theme(panel.grid=element_blank(),strip.background=element_rect(fill='#E4EDF0'))
rd$label <- ifelse(rd$prob==0,'0',ifelse(rd$prob<.001,'<0.001',sprintf('%.3f',rd$prob)))
b <- ggplot(rd,aes(rank,row,fill=prob))+geom_tile(colour='white')+
  geom_text(aes(label=label,colour=prob>.5),size=3.2)+scale_colour_manual(values=c('black','white'),guide='none')+
  scale_fill_gradient(low='#F3F7F9',high='#19546A',limits=c(0,1),labels=scales::label_percent())+
  scale_x_continuous(breaks=1:ncol(m))+labs(title='B. Rank-probability matrix',x='Possible rank (1 = best)',y=NULL,fill='Probability')+
  theme_minimal(base_size=11)+theme(panel.grid=element_blank(),legend.position='bottom')
export(a/b,'01_rankograms',12,10)


# 3. Contribution matrix: refit a four-treatment subnetwork.
# Retain eligible arms; discard studies with fewer than two retained arms.
keep <- c('CMM','C-SCS','DTM','HF-SCS')
d4 <- subset(dat,treatment_code %in% keep)
d4 <- subset(d4,study_id %in% names(which(table(d4$study_id)>=2)))
n4 <- fit(d4,'treatment_code')
contrib <- netmeta::netcontrib(
  n4,
  method = "shortestpath",
  common = FALSE,
  random = TRUE
)

# Convert contribution proportions to percentages when necessary.
# Validate the scale before conversion; do not renormalize rows.
cm <- as.matrix(contrib$random)
stopifnot(is.numeric(cm), all(is.finite(cm)), all(cm >= 0))

row_totals <- rowSums(cm)
tolerance <- 0.1  # percentage points

if (all(abs(row_totals - 1) < tolerance / 100)) {
  cm <- 100 * cm
} else if (!all(abs(row_totals - 100) < tolerance)) {
  stop(
    "Unexpected contribution matrix row totals: ",
    paste(signif(row_totals, 6), collapse = ", ")
  )
}

stopifnot(all(abs(rowSums(cm) - 100) < tolerance))

# Match comparison identities regardless of their orientation.
comparison_key <- function(x) {
  vapply(strsplit(x, ':', fixed=TRUE), function(z) {
    paste(sort(trimws(z)), collapse=':')
  }, character(1))
}
comparison_order <- c('CMM:C-SCS','CMM:DTM','CMM:HF-SCS',
                      'C-SCS:DTM','C-SCS:HF-SCS','DTM:HF-SCS')
ri <- match(comparison_key(comparison_order), comparison_key(rownames(cm)))
ci <- match(comparison_key(comparison_order), comparison_key(colnames(cm)))
stopifnot(!anyNA(ri), !anyNA(ci), nrow(cm)==6L, ncol(cm)==6L)
cm <- cm[ri, ci, drop=FALSE]
dimnames(cm) <- list(comparison_order, comparison_order)
write.csv(cm,file.path(out,'contributions_percent.csv'))
cd <- as.data.frame(as.table(cm)); names(cd) <- c('target','direct','pct')
pretty <- function(x) gsub(':',' vs ',x,fixed=TRUE)
cd$target <- factor(pretty(cd$target),levels=rev(pretty(rownames(cm))))
cd$direct <- factor(pretty(cd$direct),levels=pretty(colnames(cm)))
p <- ggplot(cd,aes(direct,target))+geom_tile(fill='#F7F9FA',colour='#C9D8DF',linewidth=.55)+
  geom_point(data=subset(cd,pct>0),aes(size=pct,fill=pct),shape=21,colour='#345563',stroke=.3)+
  geom_text(data=subset(cd,pct>=10),aes(label=sprintf('%.0f%%',pct),colour=pct>=35),size=3.2,fontface='bold')+
  scale_colour_manual(values=c('black','white'),guide='none')+
  scale_fill_gradient(low='#E0EDF2',high='#315E70',limits=c(0,100),guide='none')+
  scale_size_area(max_size=23,limits=c(0,100),breaks=c(10,25,50,75,100),labels=function(x)paste0(x,'%'))+
  labs(x='Direct treatment comparison',y='Network treatment estimate',size='Contribution')+
  theme_minimal(base_size=12)+theme(panel.grid=element_blank(),axis.text.x=element_text(angle=40,hjust=1),legend.position='bottom',axis.title=element_text(face='bold'),legend.title=element_text(face='bold'))+
  guides(size=guide_legend(title.position='top',title.hjust=.5,override.aes=list(fill='#7695A1')))
export(p,'02_contribution_matrix',12,10.2)


# 4. Net heat plot: restrict to original two-arm studies in the four-node network.
# This avoids multi-arm design labels. Preset tau to the fitted REML estimate.
ids2 <- names(which(table(dat$study_id)==2))
dh <- subset(d4,study_id %in% ids2)
nh <- fit(dh,'treatment_code')
write.csv(data.frame(tau=nh$tau),file.path(out,'netheat_tau.csv'),row.names=FALSE)
# Use a local copy of the plotting function so package internals remain unchanged.
# Intercept only graphical axis calls and margin settings.
heat <- function() {
  ns <- asNamespace("netmeta")
  plot_env <- new.env(parent = ns)
  plot_env$axis <- function(side, ..., labels = TRUE) {
    if (is.character(labels) && side %in% c(2, 3)) {
      labels <- gsub(":", " vs ", labels, fixed = TRUE)
    }
    graphics::axis(side, ..., labels = labels)
  }
  plot_env$par <- function(...) {
    args <- list(...)
    if (!is.null(args$mar)) {
      args$mar[2] <- max(args$mar[2], 10)
      args$mar[3] <- max(args$mar[3], 10)
      args$mar[4] <- max(args$mar[4], 5)
    }
    do.call(graphics::par, args)
  }
  for (nm in c("va.image", "legend.col", "netheat")) {
    fun <- get(nm, envir = ns, inherits = FALSE)
    environment(fun) <- plot_env
    assign(nm, fun, envir = plot_env)
  }
  op <- graphics::par(no.readonly = TRUE)
  on.exit(graphics::par(op), add = TRUE)
  graphics::par(xpd = NA)
  plot_env$netheat(nh, random = TRUE, tau.preset = nh$tau,
                   showall = TRUE)
}
pdf(file.path(out, "03_net_heat.pdf"), width = 10, height = 8)
heat()
dev.off()
png(file.path(out, "03_net_heat.png"), width = 10, height = 8,
    units = "in", res = 600, bg = "white")
heat()
dev.off()
tiff(file.path(out, "03_net_heat.tiff"), width = 10, height = 8,
     units = "in", res = 600, compression = "lzw", bg = "white")
heat()
dev.off()


# 5. Vitruvian-style plot. These values reproduce the illustrative labels,
# NOT estimates calculated from the workbook. Confidence categories are assigned
# for demonstration, not derived from a formal CINeMA assessment.
v <- data.frame(outcome=c('\u226550% pain response\n(higher is better)','\u226530% pain response\n(higher is better)',
 'Functional improvement\n(higher is better)','All-cause discontinuation\n(lower is better)','Any adverse event\n(lower is better)'),
 dtm=c(53,66,48,8,27),cmm=c(10,22,18,12,18),confidence=factor(c('Moderate','High','Moderate','Low','Low'),levels=c('High','Moderate','Low')))
write.csv(v,file.path(out,'vitruvian_illustrative_inputs.csv'),row.names=FALSE)
v$angle <- pi/2-(seq_len(nrow(v))-.5)*2*pi/nrow(v)
inner <- .35; outer <- 1.35
xy <- function(r,a) data.frame(x=r*cos(a),y=r*sin(a))
wedges <- do.call(rbind,lapply(seq_len(nrow(v)),function(i){
  ang <- seq(v$angle[i]-.49,v$angle[i]+.49,length.out=120)
  z <- rbind(xy(inner+v$dtm[i]/100,ang),xy(inner,rev(ang)))
  transform(z,id=i,confidence=v$confidence[i])
}))
rings <- do.call(rbind,lapply(c(0,.25,.5,.75,1,1.55),function(r)transform(xy(inner+r,seq(0,2*pi,length.out=361)),ring=r)))
labels <- cbind(v,xy(1.18,v$angle))
# Keep all numeric labels outside the wedges, on fixed radial positions.
markers <- cbind(v,xy(1.35,v$angle))
outcomes <- cbind(v,xy(1.62,v$angle))
outcomes$hjust <- ifelse(cos(v$angle)>.2,0,ifelse(cos(v$angle)< -.2,1,.5))
sector_angles <- as.vector(outer(v$angle,c(-.49,.49),'+'))
sectors <- cbind(xy(inner,sector_angles),xy(1.35,sector_angles))
names(sectors) <- c('x','y','xend','yend')
ends <- cbind(xy(inner+v$dtm/100,v$angle),xy(1.12,v$angle)); names(ends)<-c('x','y','xend','yend')
radial_scale <- cbind(xy(inner+seq(.25,1,.25),pi*.93),label=paste0(seq(25,100,25),'%'))
pv <- ggplot()+geom_path(data=rings,aes(x,y,group=ring),colour='#C9D8DF',linewidth=.35)+
 geom_segment(data=sectors,aes(x,y,xend=xend,yend=yend),colour='#C9D8DF',linewidth=.3)+
 geom_polygon(data=wedges,aes(x,y,group=id,fill=confidence),colour=NA)+
 geom_segment(data=ends,aes(x,y,xend=xend,yend=yend),colour='grey55',linewidth=.3)+
 geom_label(data=labels,aes(x,y,label=paste0(dtm,'%'),fill=confidence),colour='white',size=3,label.padding=grid::unit(.08,'lines'),show.legend=FALSE)+
 geom_point(data=markers,aes(x,y,shape='CMM comparator'),size=8,fill='#DCEFF7',colour='#345563')+
 geom_text(data=markers,aes(x,y,label=paste0(cmm,'%')),size=3,fontface='bold')+
 geom_text(data=outcomes,aes(x,y,label=outcome,hjust=hjust),size=3.4)+
 geom_text(data=radial_scale,aes(x,y,label=label),size=2.8,fontface='bold',colour='#345563')+
 annotate('text',x=0,y=0,label='DTM SCS\nversus CMM',fontface='bold',size=4)+
 scale_fill_manual(values=c(High='#48286F',Moderate='#8964B0',Low='#C3A4D5'),name='Confidence in evidence')+
 scale_shape_manual(values=c('CMM comparator'=21),name=NULL)+
 guides(shape=guide_legend(override.aes=list(fill='#DCEFF7',size=5)))+
 coord_equal(xlim=c(-2.65,2.65),ylim=c(-2.05,2.05),clip='off')+theme_void()+
 theme(legend.position='bottom',legend.box='vertical',legend.title=element_text(face='bold'),
       plot.background=element_rect(fill='white',colour=NA),plot.margin=margin(15,15,15,15))
export(pv,'04_vitruvian',11,11)


# 6. Record software versions and fitted objects for reproducibility.
writeLines(capture.output(sessionInfo()),file.path(out,'sessionInfo.txt'))
saveRDS(list(full=nma,contribution=n4,heat=nh),file.path(out,'models.rds'))
