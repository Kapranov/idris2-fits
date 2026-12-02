module Main

import Data.FITS

acisRegions : List FitsRegion
acisRegions =
  [ MkFitsRegion (RegCircle 50.0 50.0 20.0) True 1
  , MkFitsRegion (RegCircle 50.0 50.0 5.0) False 1
  , MkFitsRegion (RegBox 100.0 100.0 16.0 8.0 30.0) True 2
  , MkFitsRegion (RegPolygon [(10.0, 10.0), (20.0, 10.0), (15.0, 20.0)]) True 3
  ]

main : IO ()
main = do
  Right () <- writeRegionFile "acis_mask.fits" "Chandra ACIS Mask" RegionPixels acisRegions
    | Left err => putStrLn ("REGION Write Error: " ++ err)
  putStrLn "Wrote verified HEASARC FITS REGION mask to acis_mask.fits!"

  Right decRegs <- readRegionFile "acis_mask.fits"
    | Left err => putStrLn ("REGION Read Error: " ++ err)
  putStrLn ("Read back " ++ show (length decRegs) ++ " region shapes from acis_mask.fits.")
  putStrLn ("Point (60, 50) inside annulus mask: " ++ show (pointInRegions decRegs (60.0, 50.0)))
  putStrLn ("Point (51, 50) excluded by core hole: " ++ show (pointInRegions decRegs (51.0, 50.0)))
  putStrLn ("Point (15, 14) inside triangle polygon: " ++ show (pointInRegions decRegs (15.0, 14.0)))
