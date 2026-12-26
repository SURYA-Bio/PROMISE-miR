# Each list entry is one self-contained plot with a descriptive filename.
sp_style <- function() {
  ggplot2::theme_classic(base_size=12) +
    ggplot2::theme(plot.title=ggplot2::element_text(face="bold",size=14),
      plot.subtitle=ggplot2::element_text(colour="#435968",size=10),
      plot.title.position="plot", legend.position="bottom")
}

sp_trends <- function(b) {
  p <- ggplot2::ggplot(b,ggplot2::aes(bin,relative_scored_count,colour=dataset)) +
    ggplot2::geom_hline(yintercept=1,colour="grey75") +
    ggplot2::geom_point(size=2) +
    ggplot2::scale_colour_manual(values=c("#306595","#BF503C")) +
    ggplot2::labs(title="Genes with nonzero program scores by target degree",
      subtitle="Each dataset uses its own first bin as the reference",
      x="Target-degree bin (low to high)",y="Count relative to bin 1",colour=NULL) + sp_style()
  if (max(b$bin)>1) p <- p + ggplot2::geom_line()
  if (max(b$bin)>2) p <- p + ggplot2::geom_smooth(method="lm",formula=y~x,se=FALSE,linetype=2)
  p
}

sp_plots <- function(s) {
  x <- s$d
  b <- s$bins
  a <- s$summary
  plots <- list()
  blue <- "#306595"
  red <- "#BF503C"
  green <- "#007C68"
  label <- function(text) paste(s$label,text,sep=" - ")
  qtext <- sprintf("BH q <= %.3g",s$cutoff)
  pop <- sprintf("%s tested, %s in the BH family, %s meet %s",
                 a$tested,a$bh_family,a$passing,qtext)
  # Affine scale with a common zero for both y axes. Single-bin runs have no trend.
  scale <- max(abs(b$mean_score)) / max(c(1,100*b$fraction_nonzero))
  if (scale==0) scale <- 1
  p <- ggplot2::ggplot(b,ggplot2::aes(x=bin)) +
    ggplot2::geom_point(ggplot2::aes(y=mean_score),colour=red,size=2.3) +
    ggplot2::geom_point(ggplot2::aes(y=100*fraction_nonzero*scale),colour=blue,shape=15,size=2.3) +
    ggplot2::scale_y_continuous(sec.axis=ggplot2::sec_axis(
      transform=function(y) y/scale,name="Genes with nonzero scores (%)")) +
    ggplot2::labs(title=label("Program scores by target degree"),
      subtitle=sprintf("%s background genes in %d bins",a$background_genes,nrow(b)),
      x="Target-degree bin (low to high)",y="Mean program score") + sp_style() +
    ggplot2::theme(axis.title.y.left=ggplot2::element_text(colour=red),
                   axis.title.y.right=ggplot2::element_text(colour=blue))
  if (nrow(b)>1L) p <- p +
    ggplot2::geom_line(ggplot2::aes(y=mean_score),colour=red) +
    ggplot2::geom_line(ggplot2::aes(y=100*fraction_nonzero*scale),colour=blue)
  plots$gene_score_by_degree <- p

  z <- data.frame(value=c(x$null_z_uniform,x$null_z),
                  model=rep(c("Uniform","Degree matched"),each=nrow(x)))
  z <- z[is.finite(z$value),]
  if (nrow(z)) {
    plots$null_z_distributions <- ggplot2::ggplot(z,ggplot2::aes(value)) +
      ggplot2::geom_histogram(ggplot2::aes(fill=model,y=ggplot2::after_stat(density)),
                             binwidth=.15,position="identity",alpha=.6) +
      ggplot2::stat_function(fun=stats::dnorm,linetype=2) +
      ggplot2::scale_fill_manual(values=c("Uniform"=red,"Degree matched"=blue)) +
      ggplot2::labs(title=label("Specificity under two null models"),
        subtitle=sprintf("Median z, uniform %.2f and matched %.2f. Dashed curve shows the standard normal.",
                         a$uniform_median,a$matched_median),
        x="Targeting-specificity z",y="Density",fill=NULL) + sp_style()
  }
  pairs <- x[is.finite(x$null_z) & is.finite(x$null_z_uniform),]
  if (nrow(pairs)) {
    hit <- pairs[pairs$hit,]
    highlighted <- head(hit[order(-hit$null_z),],4)
    plots$matched_vs_uniform_z <- ggplot2::ggplot(pairs,ggplot2::aes(null_z_uniform,null_z)) +
      ggplot2::geom_abline(slope=1,intercept=0,linetype=2) +
      ggplot2::geom_point(ggplot2::aes(colour=null_n_targets),size=1.15,alpha=.8) +
      ggplot2::scale_colour_viridis_c(transform="log10") +
      ggplot2::geom_point(data=hit,shape=1,size=3,colour=green) +
      ggrepel::geom_text_repel(data=highlighted,ggplot2::aes(label=name),seed=1,
                               size=3.3,colour=green,max.overlaps=Inf) +
      ggplot2::labs(title=label("Effect of target-degree matching"),
        subtitle=sprintf("z increased for %d of %d comparable miRNAs. Circles indicate %s.",
                         a$increased,a$comparable_z,qtext),
        x="Uniform z",y="Degree-matched z",colour="Targets") + sp_style()
  }
  ranked <- x[is.finite(x$null_z) & is.finite(x$rank),]
  if (nrow(ranked)) {
    ranked$status <- ifelse(ranked$hit,qtext,ifelse(ranked$rank<=4,"Top four by priority","Other"))
    colors <- setNames(c(green,"#CD7719","#B9C7D0"),c(qtext,"Top four by priority","Other"))
    marked <- ranked[ranked$status!="Other",]
    tagged <- rbind(marked[marked$rank<=4,],head(marked[marked$rank>4,],4))
    plots$integrated_rank_vs_specificity <- ggplot2::ggplot(ranked,ggplot2::aes(rank,null_z)) +
      ggplot2::geom_hline(yintercept=0,colour="grey80") +
      ggplot2::geom_point(ggplot2::aes(colour=status),size=1.05,alpha=.75) +
      ggplot2::geom_point(data=marked,ggplot2::aes(colour=status),size=2.2) +
      ggrepel::geom_text_repel(data=tagged,ggplot2::aes(label=name),seed=1,
                               size=3.3,max.overlaps=Inf) +
      ggplot2::scale_x_log10() + ggplot2::scale_colour_manual(values=colors) +
      ggplot2::labs(title=label("Integrated priority and targeting specificity"),
        subtitle=paste(nrow(ranked),"miRNAs have both a priority rank and a finite z score"),
        x="Integrated priority rank (log scale)",y="Degree-matched z",colour=NULL) + sp_style()
  }
  # Select on empirical P, resolve ties by z, and show the selected set in z order.
  use <- x[is.finite(x$null_z),]
  if (nrow(use)) {
    ix <- order(use$empirical_p_right,-use$null_z,use$mirna_key,method="radix")
    d <- head(use[ix,],s$top_n)
    d <- d[order(d$null_z,d$mirna_key,method="radix"),]
    d$display <- factor(d$name,levels=unique(d$name))
    d$annotation <- sprintf("q = %.3g",d$empirical_fdr_right)
    plots$lowest_empirical_p_by_z <- ggplot2::ggplot(d,ggplot2::aes(null_z,display)) +
      ggplot2::geom_col(ggplot2::aes(fill=hit),width=.78,orientation="y") +
      ggplot2::scale_fill_manual(values=c("TRUE"=green,"FALSE"="#BACAD3"),guide="none") +
      ggplot2::geom_text(ggplot2::aes(x=pmax(null_z,0),label=annotation),hjust=-.1,size=2.95) +
      ggplot2::scale_x_continuous(expand=ggplot2::expansion(mult=c(.04,.32),add=c(0,.3))) +
      ggplot2::labs(title=label("Lowest empirical P values, ordered by z"),
        subtitle=paste0(nrow(d)," candidates. Green bars meet ",qtext,"."),x="Degree-matched z",y=NULL) +
      sp_style() + ggplot2::theme(axis.text.y=ggplot2::element_text(size=9))
  }
  plots$empirical_p_distribution <- ggplot2::ggplot(x,ggplot2::aes(empirical_p_right)) +
    ggplot2::geom_histogram(binwidth=.025,boundary=0,fill=blue) +
    ggplot2::geom_hline(yintercept=nrow(x)/40,linetype=2) +
    ggplot2::labs(title=label("Observed empirical P values"),subtitle=pop,
      x="Empirical upper-tail P",y="Candidates",caption="Dashed line shows the uniform expectation.") + sp_style()
  i <- seq_len(min(60L,nrow(x)))
  bh <- data.frame(i=i,p=sort(x$empirical_p_right)[i],threshold=s$cutoff*i/a$bh_family)
  p <- ggplot2::ggplot(bh,ggplot2::aes(i,p)) + ggplot2::geom_point(colour=blue) +
    ggplot2::scale_y_log10() +
    ggplot2::labs(title=label("Benjamini-Hochberg threshold"),subtitle=pop,
      x="Empirical P rank",y="Empirical P (log scale)") + sp_style()
  if (s$cutoff>0 && length(i)>1) p <- p +
    ggplot2::geom_line(ggplot2::aes(y=threshold),colour=green,linewidth=.85) +
    ggplot2::labs(caption=sprintf("Green line shows %.3g x rank / %d.",s$cutoff,a$bh_family))
  plots$bh_threshold <- p
  plots
}