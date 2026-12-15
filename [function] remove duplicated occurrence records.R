# helper function which reduces multiples of identical records.
# the function finds the raster cell of each provided record, and returns the centers of all occupied cells as new coordinates.
# therefore, reference raster has to be in the same resolution as environmental data which will be used in later SDMs.

one.rec.per.grid.cell <- function(ref.raster, 
                                  occurences) {
  cells <- cellFromXY(ref.raster, occurences) %>% 
    unique()
  coords <- xyFromCell(ref.raster, cells)
}