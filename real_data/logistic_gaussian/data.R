# Compositional datasets of the paper, from the package compositions.

# The seeds of the tests depend on `id`, the position of the dataset in the list
# first examined
datasets <- read.table(header = TRUE, text = "
  id  dataset                 object        parts
  12  Activity31              Activity31    teac,cons,admi,rese,wake,slee
   2  ArcticLake              ArcticLake    sand,silt,clay
   4  ClamEast                ClamEast      dl,dm,ds,ll,lm,ls
   6  HouseholdExp            HouseholdExp  Housing,Food,Other,Services
  22  PogoJump                PogoJump      yat,yee,sam
   8  Sediments               Sediments     sand,silt,clay
  25  WhiteCells_microscopic  WhiteCells    mG,mL,mM
  28  Yatquat_panel           Yatquat       paFL,paSK,paST
")

# Parts of a dataset, divided by their sum
composition <- function(dataset) {
  info <- datasets[datasets$dataset == dataset, ]
  x <- get(data(list = info$object, package = "compositions"))
  x <- data.matrix(x[, strsplit(info$parts, ",")[[1]]])
  x / rowSums(x)
}
