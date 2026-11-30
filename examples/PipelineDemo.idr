module Main

import Data.FITS
import Data.Vect

makeGrid32 : (Nat -> Nat -> Double) -> Vect 32 (Vect 32 Double)
makeGrid32 f = tabulate (\y => tabulate (\x => f (finToNat x) (finToNat y)))

syntheticSky : Nat -> Nat -> Double
syntheticSky xi yi =
  let x = cast xi
      y = cast yi
      star1 = 3000.0 * exp (negate (((x - 10.4) * (x - 10.4) + (y - 12.2) * (y - 12.2)) / 4.5))
      star2 = 1100.0 * exp (negate (((x - 23.1) * (x - 23.1) + (y - 18.7) * (y - 18.7)) / 4.5))
  in 100.0 + star1 + star2

main : IO ()
main = do
  let wcs = icrsTanRotatedWcs 16.5 16.5 10.6847 41.2687 (0.5 / 3600.0) 15.0
      img = MkFitsImage Float32 "M31 Survey" (Just "adu") (Just wcs) (makeGrid32 syntheticSky)
      (_, peaks, catalog) = extractSources defaultDetectConfig defaultPhotConfig img
  putStrLn ("Detected " ++ show (length peaks) ++ " sources.")

  Right () <- writePhotometryCatalog "survey_catalog.fits" img.object defaultPhotConfig catalog
    | Left err => putStrLn ("BINTABLE Error: " ++ err)
  putStrLn "Wrote verified FITS BINTABLE catalog to survey_catalog.fits!"

  Right () <- writePhotometryAsciiCatalog "ascii_phot.fits" img.object catalog
    | Left err => putStrLn ("ASCII TABLE Error: " ++ err)
  putStrLn "Wrote verified FITS ASCII TABLE catalog to ascii_phot.fits!"
