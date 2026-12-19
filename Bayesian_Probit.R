# Edmunds et al. (2025), Experiment 1, UD-immediate | https://osf.io/m7gyj/
# Base R only. Open in RStudio and choose Source.
# Keep all records labelled UD/imm. No parameters fitted to human responses.
# Gaussian decision threshold. Change these settings if needed.
mu <- 0.50
sigma <- 0.05
ps <- c(0.500,0.501,0.505,0.510,0.520,0.530,0.550,0.6,0.7,0.8,0.9)
sigma_grid <- sort(unique(c(sigma, (1:10)/20)))
set.seed(2025)
stopifnot(all(ps>0 & ps<1),sigma>0,mu>=0,mu<=1)
# p < .5 rewards disagreement under this voting rule.
root <- "C:/Users/RayRay/Desktop/Bayes Learning/data"
root <- Sys.getenv("BAYES_DATA_DIR", unset = root)
dest <- file.path(root, "Bayesian_Probit_results")
stopifnot(file.exists(file.path(root, "scrambled-1.csv")))
d <- subset(read.csv(file.path(root,"scrambled-1.csv")), task=="UD" & cond=="imm")
d <- d[order(d$subj,d$trial),]
stopifnot(nrow(d)>0, all(d$acc %in% 0:1))
message("Participants: ",length(unique(d$subj)))
# Each hypothesis tests a single feature, a boundary and a direction.
h <- expand.grid(feature=1:2,cut=0:100,direction=c(-1,1))
run <- function(p) {
  message("Running p = ",p)

  do.call(rbind,lapply(split(d,d$subj),function(x) {
    s <- read.csv(file.path(root,"stims-1",paste("PTP",x$subj[1],"UD IM.csv")))
    stopifnot(!anyDuplicated(s$StimulusNumber))
    s <- s[match(x$stim,s$StimulusNumber),]
    stopifnot(nrow(x)==600,all(x$trial==1:600),all(s$Category+1==x$cat))
    X <- as.matrix(s[c("Size","PixelDensity")])
    stopifnot(all(is.finite(X)))
    # Equal initial log weights
    w <- numeric(nrow(h))
    pred <- numeric(600)
    for(t in 1:600) {
      # Predict before seeing trial t feedback
      vote <- h$direction*(X[t,h$feature]-h$cut-0.5)>0
      prob <- exp(w-max(w))
      prob <- prob/sum(prob)
      b <- sum(prob[vote])
      pred[t] <- b
      # Apply feedback only after prediction
      w <- w+ifelse(vote==s$Category[t],log(p),log1p(-p))
    }
    data.frame(id=x$subj,trial=x$trial,human=x$acc,truth=s$Category,belief=pred)
  }))
}
out <- lapply(ps,run)
# P(choose B) = P(threshold < posterior vote for B).
# Integrate over all possible thresholds for a reproducible expected curve.
ref <- out[[1]]
belief <- sapply(out,function(a) a$belief)
colnames(belief) <- sprintf("p=%.3f",ps)
expected <- function(sd_value) {
  prob_B <- pnorm(belief, mean=mu, sd=sd_value)
  cbind(Human=ref$human,ref$truth*prob_B+(1-ref$truth)*(1-prob_B))
}
v <- expected(sigma)
# A separate simulation draws one threshold per trial and participant.
# Share the same draws across p values to isolate parameter effects.
threshold <- rnorm(nrow(ref),mean=mu,sd=sigma)
sampled <- 1*((belief>threshold)==ref$truth)
avg <- function(n,end) {
  ix <- out[[1]]$trial<=end
  t(sapply(split(which(ix),ceiling(out[[1]]$trial[ix]/n)),function(i)colMeans(v[i,,drop=FALSE])*100))
}
blocks <- avg(100,600)
early <- avg(10,100)
print(round(t(blocks),2))
print(round(t(early),2))
print(round(colMeans(v)*100,2))

full <- avg(10,600)
dir.create(dest, recursive=TRUE, showWarnings=FALSE)
save_csv <- function(x,name) write.csv(x,file.path(dest,paste0(name,".csv")),row.names=FALSE)
# Curve tables are percentages. Trial-level model scores are probabilities of a correct response.
save_csv(cbind(Block=1:6,blocks),"Bayesian_6blocks")
save_csv(cbind(TrialEnd=seq(10,100,10),early),"Bayesian_first100")
save_csv(cbind(TrialEnd=seq(10,600,10),full),"Bayesian_600trials")
save_csv(cbind(Subject=out[[1]]$id,Trial=out[[1]]$trial,v),"Bayesian_trial_by_trial")

save_csv(cbind(Subject=ref$id,Trial=ref$trial,Human=ref$human,
               Threshold=threshold,sampled),"Simulated_trial_by_trial")
grid_table <- do.call(rbind,lapply(sigma_grid,function(sd_value){
  m <- rowsum(expected(sd_value),ceiling(ref$trial/100))/(nrow(ref)/6)*100
  colnames(m) <- colnames(v)
  data.frame(mu=mu,sigma=sd_value,Block=1:6,m,check.names=FALSE)
}))
save_csv(grid_table,"Expected_accuracy_by_sigma")
cols <- c("#171717",colorRampPalette(c("#A65329","#D99520","#198475","#234C98","#532369"))(length(ps)))
styles <- c(1,rep(1:5,length.out=length(ps)))
draw <- function(y,x,label,title) {
  old <- par(mar=c(4.3,4.7,3.2,7.5),las=1,bty="l")
  on.exit(par(old))
  plot(x,y[,1],type="n",ylim=c(0,100),xlab=label,ylab="Accuracy (%)",main=title)
  mtext(sprintf("Gaussian threshold   |   Mean %.2f   SD %.3f",mu,sigma),side=3,line=0.1,cex=.8)
  abline(h=seq(0,100,20),col="#E6E8EA")
  abline(h=50,lty=3,col="grey65")
  for(j in ncol(y):2) lines(x,y[,j],col=cols[j],lty=styles[j],lwd=1.9)
  lines(x,y[,1],type="o",pch=16,cex=.8,lwd=2.5,col=cols[1])
  u <- par("usr")
  legend(u[2],u[4],legend=colnames(y),col=cols,lty=styles,lwd=2,
         bty="n",xpd=NA,cex=.87)
}
plot_file <- function(name,y,x,label,title) {
  png(file.path(dest,paste0(name,".png")),width=2000,height=1200,res=180)
  tryCatch(draw(y,x,label,title),finally=dev.off())
  if(interactive() && dev.size()[1]>6 && dev.size()[2]>4) draw(y,x,label,title)
}
plot_file("Bayesian_6blocks",blocks,1:6,"Block","Accuracy by block (100 trials each)")
plot_file("Bayesian_first100",early,seq(10,100,10),"Last trial in bin","First 100 trials (10 trials per bin)")
plot_file("Bayesian_600trials",full,seq(10,600,10),"Last trial in bin","All 600 trials (10 trials per bin)")
message("Results saved to ",dest)


