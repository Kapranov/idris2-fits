module Main

import Data.FITS
import Data.List
import Data.Vect

-- Define a synthetic 32x32 crowded sky image and fit the PSF catalog using idris2-fits
-- (Refer to the web document for the complete Idris 2 source code and Astropy verification commands)
makeGrid32 : (Nat -> Nat -> Double) -> Vect 32 (Vect 32 Double)
makeGrid32 f = tabulate (\y => tabulate (\x => f (finToNat x) (finToNat y)))

gaussian2D : (amp, x0, y0, sig, x, y : Double) -> Double
gaussian2D amp x0 y0 sig x y =
  let dx = x - x0
      dy = y - y0
  in amp * exp (negate ((dx * dx + dy * dy) / (2.0 * sig * sig)))

crowdedSky : Nat -> Nat -> Double
crowdedSky xi yi =
  let x   = cast xi
      y   = cast yi
      sig = 3.5 / 2.3548200450309493
      s1  = gaussian2D 2500.0 14.0 16.0 sig x y
      s2  = gaussian2D 1800.0 17.0 16.0 sig x y
  in 100.0 + s1 + s2

printStar : (Nat, PsfStarResult) -> IO ()
printStar (idx, r) =
  putStrLn ("  Star " ++ show idx
         ++ " (group " ++ show r.groupId ++ ", size=" ++ show r.groupSize ++ ")"
         ++ ": x=" ++ show r.xCenter ++ ", y=" ++ show r.yCenter
         ++ ", flux=" ++ show r.psfFlux ++ " +/- " ++ show r.psfFluxErr
         ++ ", chi2_red=" ++ show r.reducedChi2)

main : IO ()
main = do
  let wcs = icrsTanRotatedWcs 16.5 16.5 10.6847 41.2687 (0.5 / 3600.0) 15.0
      img = MkFitsImage Float32 "M31 Crowded Cluster" (Just "adu") (Just wcs) (makeGrid32 crowdedSky)
      res = fitPsfCatalog defaultPsfFitConfig img [(14.0, 16.0), (17.0, 16.0)]

  putStrLn ("Jointly fitted " ++ show (length res) ++ " blended PSF sources:")
  traverse_ printStar (zip [1 .. length res] res)

  Right () <- writePsfCatalog "psf_catalog.fits" img.object defaultPsfFitConfig res
    | Left err => putStrLn ("PSF Catalog Error: " ++ err)
  putStrLn "Wrote verified 22-column FITS BINTABLE catalog to psf_catalog.fits!"
