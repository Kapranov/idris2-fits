module Main

import Data.FITS
import Data.List
import Data.Maybe
import System

inspectFile : String -> IO ()
inspectFile path = do
  putStrLn ("=== Inspecting: " ++ path ++ " ===")
  Right doc <- openFits path
    | Left err => putStrLn ("  [ERROR] " ++ err)
  let obj = fromMaybe "(none)" (lookupStr "OBJECT" doc.primaryCards)
  putStrLn ("  Primary OBJECT : " ++ obj)
  putStrLn ("  Total HDUs     : " ++ show (length doc.hdus))
  traverse_ (\(idx, hdu) => putStrLn ("    [" ++ show idx ++ "] " ++ summarizeHdu hdu))
            (zip [1 .. length doc.hdus] doc.hdus)

main : IO ()
main = do
  args <- getArgs
  let targets = case drop 1 args of
        []    => ["survey_catalog.fits", "psf_catalog.fits", "compressed_rice.fits",
                  "mef_observatory_cutout.fits", "acis_mask.fits", "vla_vis.fits"]
        paths => paths
  traverse_ inspectFile targets
