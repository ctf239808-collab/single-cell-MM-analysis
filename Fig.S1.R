
## === Fig.S1 ===

p=FeaturePlot(scRNA_harmony,features = c("SDC1"),
              slot = "data",label.size = 6,pt.size = 1.2)+
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression')+
  labs(title = "Plasma cells: SDC1")+guides(color=F)+
  annotate(geom = 'segment', y = Inf, yend = Inf, color = 'black', x = -Inf, xend = Inf, size = 1)+
  annotate(geom = 'segment', x = Inf, xend = Inf, color = 'black', y = -Inf, yend = Inf, size = 0.5) 

p=FeaturePlot(scRNA_harmony,features = c("CD3D"),
              slot = "data",label.size = 6,pt.size = 1.2)+
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression')+
  labs(title = "T cells: CD3D")+guides(color=F)+
  annotate(geom = 'segment', y = Inf, yend = Inf, color = 'black', x = -Inf, xend = Inf, size = 1)+
  annotate(geom = 'segment', x = Inf, xend = Inf, color = 'black', y = -Inf, yend = Inf, size = 0.5) 
p=FeaturePlot(scRNA_harmony,features = c("CD14"),
              slot = "data",label.size = 6,pt.size = 1.2)+
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression')+
  labs(title = "CD14+monocytes: CD14")+guides(color=F)+
  annotate(geom = 'segment', y = Inf, yend = Inf, color = 'black', x = -Inf, xend = Inf, size = 1)+
  annotate(geom = 'segment', x = Inf, xend = Inf, color = 'black', y = -Inf, yend = Inf, size = 0.5) 
p=FeaturePlot(scRNA_harmony,features = c("MS4A7"),
              slot = "data",label.size = 6,pt.size = 1.2)+
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression')+
  labs(title = "CD16+monocytes: MS4A7")+guides(color=F)+
  annotate(geom = 'segment', y = Inf, yend = Inf, color = 'black', x = -Inf, xend = Inf, size = 1)+
  annotate(geom = 'segment', x = Inf, xend = Inf, color = 'black', y = -Inf, yend = Inf, size = 0.5)

p=FeaturePlot(scRNA_harmony,features = c("GNLY"),
              slot = "data",label.size = 6,pt.size = 1.2)+
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression')+
  labs(title = "NK cells: GNLY")+guides(color=F)+
  annotate(geom = 'segment', y = Inf, yend = Inf, color = 'black', x = -Inf, xend = Inf, size = 1)+
  annotate(geom = 'segment', x = Inf, xend = Inf, color = 'black', y = -Inf, yend = Inf, size = 0.5)
p=FeaturePlot(scRNA_harmony,features = c("IGLL1"),
              slot = "data",label.size = 6,pt.size = 1.2)+
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression')+
  labs(title = "Pre-B cells: IGLL1")+guides(color=F)+
  annotate(geom = 'segment', y = Inf, yend = Inf, color = 'black', x = -Inf, xend = Inf, size = 1)+
  annotate(geom = 'segment', x = Inf, xend = Inf, color = 'black', y = -Inf, yend = Inf, size = 0.5)
p=FeaturePlot(scRNA_harmony,features = c("DNTT"),
              slot = "data",label.size = 6,pt.size = 1.2)+
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression')+
  labs(title = "Pro-B cells: DNTT")+guides(color=F)+
  annotate(geom = 'segment', y = Inf, yend = Inf, color = 'black', x = -Inf, xend = Inf, size = 1)+
  annotate(geom = 'segment', x = Inf, xend = Inf, color = 'black', y = -Inf, yend = Inf, size = 0.5)

p=FeaturePlot(scRNA_harmony,features = c("MS4A1"),
              slot = "data",label.size = 6,pt.size = 1.2)+
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression')+
  labs(title = "B cells: MS4A1")+guides(color=F)+
  annotate(geom = 'segment', y = Inf, yend = Inf, color = 'black', x = -Inf, xend = Inf, size = 1)+
  annotate(geom = 'segment', x = Inf, xend = Inf, color = 'black', y = -Inf, yend = Inf, size = 0.5)

p=FeaturePlot(scRNA_harmony,features = c("LILRA4"),
              slot = "data",label.size = 6,pt.size = 1.2)+
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression')+
  labs(title = "pDCs: LILRA4")+guides(color=F)+
  annotate(geom = 'segment', y = Inf, yend = Inf, color = 'black', x = -Inf, xend = Inf, size = 1)+
  annotate(geom = 'segment', x = Inf, xend = Inf, color = 'black', y = -Inf, yend = Inf, size = 0.5)
p=FeaturePlot(scRNA_harmony,features = c("AVP"),
              slot = "data",label.size = 6,pt.size = 1.2)+
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression')+
  labs(title = "HSCs: AVP")+guides(color=F)+
  annotate(geom = 'segment', y = Inf, yend = Inf, color = 'black', x = -Inf, xend = Inf, size = 1)+
  annotate(geom = 'segment', x = Inf, xend = Inf, color = 'black', y = -Inf, yend = Inf, size = 0.5)
p=FeaturePlot(scRNA_harmony,features = c("MPO"),
              slot = "data",label.size = 6,pt.size = 1.2)+
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression')+
  labs(title = "GMPs: MPO")+guides(color=F)+
  annotate(geom = 'segment', y = Inf, yend = Inf, color = 'black', x = -Inf, xend = Inf, size = 1)+
  annotate(geom = 'segment', x = Inf, xend = Inf, color = 'black', y = -Inf, yend = Inf, size = 0.5)
p=FeaturePlot(scRNA_harmony,features = c("CXCL12"),
              slot = "data",label.size = 6,pt.size = 1.2)+
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression')+
  labs(title = "Stromal cells: CXCL12")+guides(color=F)+
  annotate(geom = 'segment', y = Inf, yend = Inf, color = 'black', x = -Inf, xend = Inf, size = 1)+
  annotate(geom = 'segment', x = Inf, xend = Inf, color = 'black', y = -Inf, yend = Inf, size = 0.5)

p=FeaturePlot(scRNA_harmony,features = c("CLEC10A"),
              slot = "data",label.size = 6,pt.size = 1.2)+
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression')+
  labs(title = "mDCs: CLEC10A")+guides(color=F)+
  annotate(geom = 'segment', y = Inf, yend = Inf, color = 'black', x = -Inf, xend = Inf, size = 1)+
  annotate(geom = 'segment', x = Inf, xend = Inf, color = 'black', y = -Inf, yend = Inf, size = 0.5)
p=FeaturePlot(scRNA_harmony,features = c("PPBP"),
              slot = "data",label.size = 6,pt.size = 1.2)+
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression')+
  labs(title = "Megakaryocytes: PPBP")+guides(color=F)+
  annotate(geom = 'segment', y = Inf, yend = Inf, color = 'black', x = -Inf, xend = Inf, size = 1)+
  annotate(geom = 'segment', x = Inf, xend = Inf, color = 'black', y = -Inf, yend = Inf, size = 0.5)

p=FeaturePlot(scRNA_harmony,features = c("PKIG"),
              slot = "data",label.size = 6,pt.size = 1.2)+
  scale_color_gradientn(colours = viridis::plasma(20), limits = c(0,3), oob = scales::squish, name = 'expression')+
  labs(title = "MEPs: PKIG")+guides(color=F)+
  annotate(geom = 'segment', y = Inf, yend = Inf, color = 'black', x = -Inf, xend = Inf, size = 1)+
  annotate(geom = 'segment', x = Inf, xend = Inf, color = 'black', y = -Inf, yend = Inf, size = 0.5)

Idents(scRNA_harmony)=scRNA_harmony@meta.data$anno
table(Idents(scRNA_harmony))
My_levels <- c("HSCs","GMPs","Pre-B cells","Pro-B cells","B cells","Plasma cells","T cells",
               "NK cells","CD14+monocytes","CD16+monocytes","pDCs","Stromal cells",
               "mDCs","Megakaryocytes","MEPs")
Idents(scRNA_harmony) <- factor(Idents(scRNA_harmony), levels= My_levels)
features=c("AVP","MPO","TCL1A","DNTT","MS4A1","SDC1","CD3D","GNLY","CD14","MS4A7",
           "LILRA4","CXCL12","CLEC10A","PPBP","PKIG")
VlnPlot(scRNA_harmony, features = features[15],pt.size = 0.5)
