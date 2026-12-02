# Indian monsoon variations on decadal time scales 

## Coursework for Climatology III - R code

### By Rosa Sandmann & Anni Myllymäki

### Full code:

```r

library(ncdf4)
library(maps)

setwd("~/Documents/Uni/Bern /Inhaltliches/1. Semester/Climatology III/Daten")
outdir <- "~/Documents/Uni/Bern /Inhaltliches/1. Semester/Climatology III/Poster/Plots"


############
#Read data:
file1 <- nc_open("ModE-RA_ensmean_totprec_abs_1420-2009.nc")
file2 <- nc_open("ModE-RA_ensmean_slp_abs_1420-2009.nc")

lon1 <- file1$dim[[2]]$vals
lat1 <- file1$dim[[3]]$vals
time1 <- file1$dim[[1]]$vals


lon2 <- file2$dim[[2]]$vals
lat2 <- file2$dim[[3]]$vals
time2 <- file2$dim[[1]]$vals

sum(lon1==lon2)
sum(lat1==lat2)
sum(time1==time2)
#all equal

precip <- ncvar_get(file1,varid="totprec")
slp <- ncvar_get(file2,varid="slp")


#Generate array: lon, lat, year, mon 
precip2 <- array(precip,dim=c(length(lon1),length(lat1),12,length(time1)/12))
precip3 <- aperm(precip2,c(1,2,4,3))

slp2 <- array(slp,dim=c(length(lon2),length(lat2),12,length(time2)/12))
slp3 <- aperm(slp2,c(1,2,4,3))


#Create June-September mean values:
precip.JJAS <- apply(precip3[,,,6:9],c(1:3),mean, na.rm=TRUE)
slp.JJAS <- apply(slp3[,,,6:9],c(1:3),mean, na.rm=TRUE)

#Define the years
years <- 1421:2008


#Selection values over India: 
lat  <- which(lat1 > 5 & lat1 < 30)
lon <- which(lon1 > 65 & lon1 < 100)
precip <- precip.JJAS[lon,lat,]



############
#Time series plot: Precipitation Anomalies over India

#Seasonal sum in mm:
days <- c(30,31,31,30)
precip.JJAS.sum <- apply(precip3[lon,lat,,6:9], c(1:3), function(x) sum(x*days))*86400

#Area-weighting over India
weights <- matrix(rep(cos(3.14159 * lat1[lat] / 180), each=length(lon)),nrow=length(lon), ncol=length(lat))
precip_mean <- apply(precip.JJAS.sum, 3, function(x) {sum(x * weights) / sum(weights)})

#Anomalies
precip_anom <- precip_mean - mean(precip_mean, na.rm=TRUE)


#Plot: blue = more rain, brown = less rain
pdf(file.path(outdir, "precipitation_anomalies_India.pdf"), width=8, height=5)
plot(years, precip_anom, type="h", lwd=1, col=ifelse(precip_anom >= 0, "royalblue", "sienna"),
     xlab="Year", ylab="Precipitation anomalies (mm/season)",
     main="JJAS precipitation anomalies over India")
abline(h=0)
dev.off()



############
#Preparation principal component analysis: standardize, weight by sqrt(cos(lat))), melt into array
y.scaled_precip <- apply(precip,c(1,2),scale)
y.weighted_precip <- apply(y.scaled_precip,c(1,2),"*",sqrt(cos(3.14159*lat1[lat]/180))) 
y.perm_precip <- aperm(y.weighted_precip,c(2,3,1))
y.mat_precip <- matrix(y.perm_precip,nrow=dim(precip)[3],ncol=length(lon)*length(lat))


#Principal Component Analysis:
pc_precip <- prcomp(y.mat_precip,retx=T,scale.=F)

plotpc_precip <- matrix(pc_precip$rotation[,1],nrow=length(lon),ncol=length(lat))
plottime_precip <- pc_precip$x[,1]

plotpc_precip2 <- matrix(pc_precip$rotation[,2],nrow=length(lon),ncol=length(lat))
plottime_precip2 <- pc_precip$x[,2]


#Explained variance
explained_variance <- (pc_precip$sdev^2 / sum(pc_precip$sdev^2)) * 100

variance_PC1 <- round(explained_variance[1], 1)
variance_PC2 <- round(explained_variance[2], 1)


#Plot preparation:

#Change: revert lat
x <- lon1[lon]
y <- rev(lat1[lat])

zprecip <- plotpc_precip[,rev(1:length(lat))]
zprecip2 <- plotpc_precip2[,rev(1:length(lat))]


mycol <- c("blue4","blue2","cornflowerblue","cadetblue2","azure2","bisque1","burlywood1","brown1","brown3","darkred")

mylevsprecip <- max(max(zprecip),abs(min(zprecip)))*(c(0:10)-5)/5
mylevsprecip2 <- max(max(zprecip2),abs(min(zprecip2)))*(c(0:10)-5)/5



#PC1 time series
pdf(file.path(outdir, "precip_PC1_timeseries.pdf"), width = 8, height = 5)
plot(years, plottime_precip, type="l", xlab="Time", ylab="PC1 for Indian Monsoon Precipitation",
     main=paste0("PC1 for Indian Monsoon Precipitation (", variance_PC1, "% explained variance)"))
abline(h = 0, lty = 2)
dev.off()

#PC1 map
pdf(file.path(outdir, "precip_EOF1_map.pdf"), width = 6, height = 4)
filled.contour(x, y, zprecip, levels=mylevsprecip, col=mycol,
               plot.title=title(main="EOF1 for Indian Monsoon Precipitation", xlab="Longitude (°)", ylab="Latitude (°)"),
               plot.axes={axis(1); axis(2); map("world", interior=F, add=T)})
dev.off()

#PC2 time series
pdf(file.path(outdir, "precip_PC2_timeseries.pdf"), width = 8, height = 5)
plot(years, plottime_precip2, type="l", xlab="Time", ylab="PC2",
     main=paste0("PC2 for Indian Monsoon Precipitation (",variance_PC2, "% explained variance)"))
abline(h = 0, lty = 2)
dev.off()

#PC2 map
pdf(file.path(outdir, "precip_EOF2_map.pdf"), width = 6, height = 4)
filled.contour(x, y, zprecip2, levels=mylevsprecip2, col=mycol,
               plot.title=title(main="EOF2 for Indian Monsoon Precipitation", xlab="Longitude (°)", ylab="Latitude (°)"),
               plot.axes={axis(1); axis(2); map("world", interior=F, add=T)})
dev.off()




############
#Regression:

#SLP anomalies
slp_mean <- apply(slp.JJAS, c(1,2), mean, na.rm=TRUE)
slp_anom <- sweep(slp.JJAS, c(1,2), slp_mean, "-")


#Check for missing or invalid values
sum(!is.finite(slp.JJAS))
sum(!is.finite(plottime_precip))
sum(!is.finite(plottime_precip2))
sum(!is.finite(slp_anom))
#no missing values


#for PC1:
regression_function_PC1 <- function(fy) {
  model <- lm(plottime_precip ~ fy)
  coef(model)
}

reg_slp_PC1 <- apply(slp_anom, c(1,2), regression_function_PC1)

intercept_PC1 <- reg_slp_PC1[1,,]
beta_PC1 <- reg_slp_PC1[2,,]


#for PC2:
regression_function_PC2 <- function(fy) {
  model <- lm(plottime_precip2 ~ fy)
  coef(model)
}

reg_slp_PC2 <- apply(slp_anom, c(1,2), regression_function_PC2)

intercept_PC2 <- reg_slp_PC2[1,,]
beta_PC2 <- reg_slp_PC2[2,,]


#Plot preparation:
#Change: revert lat
x2 <- lon2
y2 <- rev(lat2)

zPC1 <- beta_PC1[,rev(1:length(lat2))]
zPC2 <- beta_PC2[,rev(1:length(lat2))]



mylevPC1 <- max(max(zPC1),abs(min(zPC1)))*(c(0:10)-5)/5
mylevPC2 <- max(max(zPC2),abs(min(zPC2)))*(c(0:10)-5)/5



pdf(file.path(outdir, "SLP_regression_PC1.pdf"), width = 6, height = 4)
filled.contour(x2,y2,zPC1,levels=mylevPC1,col=mycol,
               plot.title=title(main="SLP regression on Indian monsoon PC1", xlab="Longitude (°)", ylab="Latitude (°)"),
               plot.axes={axis(1); axis(2); map("world",interior=F,add=T)})
dev.off()


pdf(file.path(outdir, "SLP_regression_PC2.pdf"), width=8,height=5)
filled.contour(x2,y2,zPC2, levels=mylevPC2, col=mycol, 
               plot.title=title(main="SLP regression on Indian monsoon PC2", xlab="Longitude (°)", ylab="Latitude (°)"),
               plot.axes={axis(1); axis(2);map("world",interior=FALSE,add=TRUE)})
dev.off()







