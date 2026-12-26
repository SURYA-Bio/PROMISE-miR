# Standalone robustness plots. No slide coordinates or panel lettering.
rb_plots <- function(ans) {
  a <- ans$candidates
  ds <- ans$dataset_summary
  labs <- ds$dataset
  if (!length(labs) || length(labs)>2L) stop("Use one or two datasets.")
  ink <- "#192C3B"; mute <- "#466173"; line <- "#DDE5EA"
  blue <- "#2D6597"; red <- "#C14E39"; teal <- "#007864"; gold <- "#E59026"
  cols <- c(blue,red)[seq_along(labs)]
  strip <- function(x) sub("^hsa-","",x)
  txt <- function(x,y,s,...) text(x,y,s,xpd=NA,...)
  top <- function(title,subtitle) {
    # Header in normalized device coordinates, independent of axis transforms.
    f <- par("fig")
    xx <- function(p) grconvertX(f[1]+p*(f[2]-f[1]),"ndc","user")
    yy <- function(p) grconvertY(f[3]+p*(f[4]-f[3]),"ndc","user")
    header <- function(x,y,s,cex,font,col,width) {
      room <- width * par("fin")[1]
      sz <- cex*min(1,room/max(0.001,strwidth(s,units="inches",font=font,cex=cex)))
      txt(xx(x),yy(y),s,adj=c(0,.5),font=font,col=col,cex=sz)
    }
    header(.025,.949,title,1.09,2,ink,.95)
    header(.025,.897,subtitle,.87,1,mute,.95)
  }
  start <- function(x,y,log="",mar=c(3.35,3.95,4.55,1.12)) {
    par(mar=mar,mgp=c(1.95,.34,0),tcl=-.18,las=1,xaxs="i",yaxs="i",fg=ink,
        col.axis=ink,col.lab=ink,cex.axis=.89,cex.lab=.96)
    plot.new()
    plot.window(xlim=x,ylim=y,log=log)
  }
  axes <- function(x,y,xlab,ylab) {
    abline(h=y,col=line,lwd=.65)
    axis(1,at=x,labels=format(x,trim=TRUE,scientific=FALSE),lwd=.75)
    axis(2,at=y,lwd=.75)
    title(xlab=xlab,ylab=ylab)
  }
  scatter <- function(j) {
    z <- a[a$dataset==labs[j],]
    x <- z$n_targets_universe
    y <- z$priority
    hit <- which(!is.na(z$baseline_specificity_q) & z$baseline_specificity_q<=ds$baseline_cutoff[j])
    best <- which(z$baseline_rank<=25)
    lim <- c(min(x)*.82,max(x)*1.27)
    ticks <- c(1,2,5,10,20,50,100,200,500,1000,2000,5000,10000,20000)
    ticks <- ticks[ticks>=lim[1] & ticks<=lim[2]]
    ticks <- ticks[!duplicated(floor(log10(ticks)*2.8))]
    start(lim,c(-.04,1.05),"x")
    axes(ticks,(0:4)/4,"Targets in the measured gene set (log scale)","Integrated priority")
    points(x,y,pch=16,col="#758A9B65",cex=.52)
    points(x[best],y[best],pch=21,cex=.88,bg=gold,col="#955204",lwd=.44)
    points(x[hit],y[hit],pch=1,cex=1.22,col=teal,lwd=1.2)
    legend("topleft",legend=c(paste0("Top ",length(best)),sprintf("q \u2264 %.2f",ds$baseline_cutoff[j])),
           pch=c(16,1),col=c(gold,teal),text.col=ink,pt.lwd=1.3,cex=.82,
           x.intersp=.5,y.intersp=1.06,bty="n",inset=.012,bg="white")
    top(paste(labs[j],"priority and target count"),
        sprintf("Spearman correlation %.3f across %s ranked miRNAs",rb_rho(x,y),
                format(nrow(z),big.mark=",")))
  }
  bars <- function() {
    q <- ans$overlap[ans$overlap$comparator=="n_targets_universe",]
    k <- sort(unique(q$k))
    hi <- max(q$overlap)
    tick <- pretty(c(0,max(hi,3)),4)
    start(c(.45,length(k)+.55),c(0,max(tick)*1.11))
    abline(h=tick,col=line,lwd=.65)
    axis(2,at=tick,lwd=.75)
    axis(1,at=seq_along(k),labels=k,lwd=.75)
    title(xlab="Number of candidates selected per ranking",ylab="Shared candidates")
    for(j in seq_along(labs)) {
      z <- q[q$dataset==labs[j],]
      x <- match(z$k,k)+(j-(length(labs)+1)/2)*.325
      rect(x-.145,0,x+.145,z$overlap,col=cols[j],border=NA)
      text(x,z$overlap,labels=z$overlap,cex=.91,pos=3,offset=.22,col=ink,font=2)
    }
    legend("topleft",fill=cols,border=NA,legend=labs,cex=.87,bty="n",text.col=ink)
    top("Overlap with ranking by target count","Each comparison uses equal-sized shortlists")
  }
  heat <- function() {
    rr <- ans$resource_ranks
    start(c(0,1),c(0,1),mar=c(.35,.2,4.30,.2))
    types <- c("all_combined","mirtarbase_supported","mirdb_supported",
               "functional_assay_supported","reporter_supported","physical_binding_supported")
    titles <- c("All","miRTarBase","miRDB","Function","Reporter","Binding")
    levels <- c("#123D60","#286696","#5384A4","#A0BCCF","#CFDEE7","#EAF0F4")
    # Show the first six plus largest absolute rank shift outside the first six
    # among candidates covered by the saved resource comparison.
    picks <- lapply(labs,function(l) {
      p <- a[a$dataset==l & a$mirna_key %in% rr$mirna_key[rr$dataset==l],]
      extra <- which(p$baseline_rank>6)
      if(length(extra)) extra <- extra[which.max(abs(p$shift_without_unclassified[extra]))]
      p[c(which(p$baseline_rank<=6),extra),]
    })
    pp <- dplyr::bind_rows(picks)
    nr <- nrow(pp)
    widths <- c(.09,.16,.105,.129,.132,.114)
    xx <- .266+cumsum(widths)-widths/2
    text(xx,.965,titles,cex=.718,col=ink,font=2)
    hh <- min(.079,.85/(nr+.5*(length(labs)-1)))
    for(i in seq_len(nr)) {
      u <- pp[i,]; j <- match(u$dataset,labs)
      y <- .927-(i-.5+.5*(j-1))*hh
      l <- rr[rr$dataset==u$dataset & rr$mirna_key==u$mirna_key,]
      v <- l$subset_rank[match(types,l$resource_subset)]
      z <- cut(v,breaks=c(-Inf,1,5,10,25,100,Inf),labels=FALSE)
      color <- levels[z];color[is.na(color)] <- "#F4F5F6"
      rect(xx-widths/2,y-hh/2,xx+widths/2,y+hh/2,col=color,border="white",lwd=.65)
      text(xx,y,ifelse(is.na(v),"-",v),col=ifelse(!is.na(z)&z<4,"white",ink),cex=.805,font=2)
      text(.252,y,strip(u$mirna),cex=.81,adj=c(1,.5),col=ink)
      if(i==1L || pp$dataset[i-1L]!=u$dataset) {
        nn <- sum(pp$dataset==u$dataset)
        txt(.038,y-(nn-1)*hh/2,u$dataset,cex=.86,srt=90,font=2,col=cols[j])
      }
    }
    top("Candidate ranks by evidence source","Darker cells indicate higher priority within each subset")
  }
  shifts <- function(pathway) {
    name <- if(pathway) "omit_pathway" else "omit_unclassified"
    q <- ans$sensitivity
    q <- q[q$scenario==name & q$k==pmin(q$baseline_n,25L),]
    z <- a[a$baseline_rank<=25,]
    x <- z$baseline_rank
    y <- if(pathway) z$rank_without_pathway else z$rank_without_unclassified
    mx <- max(c(25,y),na.rm=TRUE)
    logy <- mx>55
    lim <- if(logy) c(.73,mx*1.62) else c(.05,mx*1.09)
    start(c(.15,26.1),lim,log=if(logy)"y" else "",mar=c(3.35,3.95,4.75,1.12))
    ys <- if(logy) c(1,3,10,25,100,300,1000,3000,10000) else c(1,5,10,15,20,25,30,40,50)
    axes(c(1,5,10,15,20,25),ys[ys<=lim[2]],"Original priority rank",
         if(logy)"Recomputed rank (log scale)" else "Recomputed rank")
    if(mx>26) abline(h=25,col="#A2AFBA",lty=3)
    v <- seq(1,25,length.out=151)
    lines(v,v,lty=2,lwd=1.05,col="#72909F")
    for(j in seq_along(labs)) {
      ok <- which(z$dataset==labs[j])
      points(x[ok],y[ok],pch=c(16,1)[j],cex=c(.9,1.29)[j],col=cols[j],lwd=1.15)
    }
    if(logy) {
      for(t in which(!is.na(y) & y>max(50,mx/20))) {
        text(x[t],y[t],paste0(strip(z$mirna[t]),"  ",y[t]),pos=if(x[t]<8)4 else 2,
             cex=.79,col=cols[match(z$dataset[t],labs)],offset=.57)
      }
    }
    sub <- paste(sprintf("%s %d/%d",q$dataset,q$top_k_retained,q$k),collapse="     ")
    top(if(pathway)"Excluding the most frequent top pathway" else "Excluding unclassified interactions",
        paste("Original top candidates retained  ",sub))
    legend(if(logy)"bottomright" else "topleft",legend=labs,pch=c(16,1)[seq_along(labs)],
           col=cols,text.col=ink,pt.lwd=1.3,cex=.83,x.intersp=.6,bty="n",inset=.01)
  }

  plots <- list()
  for (index in seq_along(labs)) {
    key <- paste0("priority_vs_target_count_", diagnostic_slug(labs[index]))
    plots[[key]] <- local({ j <- index; function() scatter(j) })
  }
  plots$target_count_overlap <- bars
  if (NROW(ans$resource_ranks)) plots$evidence_source_ranks <- heat
  plots$exclude_dominant_pathway <- function() shifts(TRUE)
  plots$exclude_unclassified_interactions <- function() shifts(FALSE)
  plots
}
