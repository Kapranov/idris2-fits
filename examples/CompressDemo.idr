module Main

import Data.FITS
import Data.Vect

makeGrid32 : (Nat -> Nat -> Bits16) -> Vect 32 (Vect 32 Bits16)
makeGrid32 f = tabulate (\y => tabulate (\x => f (finToNat x) (finToNat y)))

syntheticCcd16 : Nat -> Nat -> Bits16
syntheticCcd16 xi yi = cast adu
  where
    x : Double
    x = cast xi
    y : Double
    y = cast yi
    dx1 : Double
    dx1 = x - 11.0
    dy1 : Double
    dy1 = y - 14.0
    star1 : Double
    star1 = 4200.0 * exp (negate ((dx1 * dx1 + dy1 * dy1) / 5.0))
    adu : Int
    adu = 1000 + cast star1 + cast ((xi * 3 + yi * 5) `mod` 17)

sampleCcd : FitsImage 32 32 Bits16
sampleCcd = MkFitsImage UInt16 "M31 Tile-Compressed CCD" (Just "adu") (Just wcs) (makeGrid32 syntheticCcd16)
  where
    wcs : Wcs2D
    wcs = icrsTanWcs 16.5 16.5 10.6847 41.2687 (0.5 / 3600.0)

main : IO ()
main = do
  Right (rawR, compR) <- writeCompressedImage "compressed_rice.fits" (Rice1 32) 16 16 sampleCcd
    | Left err => putStrLn ("RICE_1 Write Error: " ++ err)
  putStrLn ("Wrote compressed_rice.fits (RICE_1): raw=" ++ show rawR ++ " B -> compressed=" ++ show compR ++ " B")

  Right (rawG, compG) <- writeCompressedImage "compressed_gzip.fits" Gzip1 16 16 sampleCcd
    | Left err => putStrLn ("GZIP_1 Write Error: " ++ err)
  putStrLn ("Wrote compressed_gzip.fits (GZIP_1): raw=" ++ show rawG ++ " B -> compressed=" ++ show compG ++ " B")

  Right (MkAnyFitsImage {w} {h} _, objR, verR) <- readCompressedImage "compressed_rice.fits"
    | Left err => putStrLn ("RICE_1 Read Error: " ++ err)
  putStrLn ("Verified compressed_rice.fits: " ++ show w ++ "x" ++ show h ++ " (" ++ objR ++ ", EXTVER=" ++ show verR ++ ")")

  Right (MkAnyFitsImage {w = wg} {h = hg} _, objG, verG) <- readCompressedImage "compressed_gzip.fits"
    | Left err => putStrLn ("GZIP_1 Read Error: " ++ err)
  putStrLn ("Verified compressed_gzip.fits: " ++ show wg ++ "x" ++ show hg ++ " (" ++ objG ++ ", EXTVER=" ++ show verG ++ ")")
