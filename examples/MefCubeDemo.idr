module Main

import Data.FITS
import Data.Vect

slicePixel : Nat -> Nat -> Nat -> Double
slicePixel ch xi yi = 50.0 + lineAmp * exp (negate ((dx * dx + dy * dy) / 4.0))
  where
    x : Double
    x = cast xi
    y : Double
    y = cast yi
    dx : Double
    dx = x - 8.0
    dy : Double
    dy = y - 8.0
    lineAmp : Double
    lineAmp = case ch of
      2 => 1500.0
      1 => 600.0
      3 => 600.0
      _ => 120.0

makeSlice16 : Nat -> Vect 16 (Vect 16 Double)
makeSlice16 ch = tabulate (\y => tabulate (\x => slicePixel ch (finToNat x) (finToNat y)))

museCube : FitsCube 16 16 5 Double
museCube = MkFitsCube Float32 "NGC 1068 MUSE IFU" (Just "10**-20 erg/s/cm2/Angstrom") (Just wcs2d) (Just spec)
             [makeSlice16 0, makeSlice16 1, makeSlice16 2, makeSlice16 3, makeSlice16 4]
  where
    wcs2d : Wcs2D
    wcs2d = icrsTanWcs 8.5 8.5 40.6696 (-0.0133) (0.2 / 3600.0)
    spec : SpectralAxis
    spec = MkSpectralAxis "WAVE" 1.0 5000.0 10.0 "Angstrom"

main : IO ()
main = do
  let whiteLight = collapseCubeSum museCube
      mef = MkMefFile "NGC 1068 Observatory Packet"
              [ CubeExt "DATA" 1 museCube
              , ImageExt "WHITE" 1 whiteLight
              ]

  Right () <- writeFitsMef "mef_observatory.fits" mef
    | Left err => putStrLn ("MEF Write Error: " ++ err)
  putStrLn "Wrote verified 3D cube + white-light image to mef_observatory.fits!"

  Right loaded <- readFitsMef "mef_observatory.fits"
    | Left err => putStrLn ("MEF Read Error: " ++ err)
  putStrLn ("Verified mef_observatory.fits: loaded " ++ show (length loaded.extensions) ++ " extensions.")
