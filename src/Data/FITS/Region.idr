module Data.FITS.Region

import Data.Bits
import Data.Buffer
import Data.List
import Data.Maybe
import Data.String
import System.File
import System.File.Buffer
import Data.FITS.Types
import Data.FITS.Binary
import Data.FITS.Checksum
import Data.FITS.MEF

------------------------------------------------------------------------
-- 1. HEASARC / CIAO / DS9 Region Shapes & Metadata Types
------------------------------------------------------------------------

public export
data RegionShape : Type where
  RegCircle  : (x, y, radius : Double) -> RegionShape
  RegAnnulus : (x, y, rInner, rOuter : Double) -> RegionShape
  RegEllipse : (x, y, semiMajor, semiMinor, rotAngDeg : Double) -> RegionShape
  RegBox     : (x, y, width, height, rotAngDeg : Double) -> RegionShape
  RegPolygon : (vertices : List (Double, Double)) -> RegionShape
  RegPoint   : (x, y : Double) -> RegionShape
  RegPie     : (x, y, rInner, rOuter, startAngDeg, stopAngDeg : Double) -> RegionShape

public export
record FitsRegion where
  constructor MkFitsRegion
  shape     : RegionShape
  include   : Bool    -- True = inclusion ("CIRCLE"), False = exclusion ("!CIRCLE")
  component : Int32   -- 1-based CIAO/HEASARC component group ID

public export
data RegionCoordUnits
  = RegionPixels      -- Coordinates in 1-based FITS image pixels ("pix")
  | RegionDegrees     -- Coordinates in ICRS sky degrees ("deg")

public export
regionUnitStr : RegionCoordUnits -> String
regionUnitStr RegionPixels  = "pix"
regionUnitStr RegionDegrees = "deg"

------------------------------------------------------------------------
-- 2. HEASARC Standard REGION BINTABLE Schema (6 Columns)
------------------------------------------------------------------------

public export
regionSchema : RegionCoordUnits -> List ColDef
regionSchema units =
  let u = Just (regionUnitStr units)
      angUnit = Just "deg"
  in [ MkColDef "SHAPE"     (ColString 16)       Nothing
     , MkColDef "X"         (ColVla ScFloat64)   u
     , MkColDef "Y"         (ColVla ScFloat64)   u
     , MkColDef "R"         (ColVla ScFloat64)   u
     , MkColDef "ROTANG"    (ColVla ScFloat64)   angUnit
     , MkColDef "COMPONENT" ColInt32             Nothing
     ]

encodeShapeFields : FitsRegion -> (String, List Double, List Double, List Double, List Double)
encodeShapeFields reg =
  let pfx = if reg.include then "" else "!"
  in case reg.shape of
       RegCircle x y r =>
         (pfx ++ "CIRCLE", [x], [y], [r], [])
       RegAnnulus x y rIn rOut =>
         (pfx ++ "ANNULUS", [x], [y], [rIn, rOut], [])
       RegEllipse x y a b ang =>
         (pfx ++ "ELLIPSE", [x], [y], [a, b], [ang])
       RegBox x y w h ang =>
         (pfx ++ "BOX", [x], [y], [w, h], [ang])
       RegPolygon pts =>
         (pfx ++ "POLYGON", map fst pts, map snd pts, [], [])
       RegPoint x y =>
         (pfx ++ "POINT", [x], [y], [], [])
       RegPie x y rIn rOut a1 a2 =>
         (pfx ++ "PIE", [x], [y], [rIn, rOut], [a1, a2])

public export
regionToBinRow : (units : RegionCoordUnits) -> FitsRegion -> BinRow (regionSchema units)
regionToBinRow _ reg =
  let (shName, xs, ys, rs, angs) = encodeShapeFields reg
  in [ shName, xs, ys, rs, angs, reg.component ]

public export
regionsToBinTable : RegionCoordUnits -> List FitsRegion -> BinTable
regionsToBinTable units regs =
  MkBinTable (regionSchema units) (map (regionToBinRow units) regs)

-- Build a MefExtension (EXTNAME = 'REGION') ready to embed in any MefFile
public export
regionExtension : (extVer : Int) -> RegionCoordUnits -> List FitsRegion -> MefExtension
regionExtension extVer units regs =
  BinTableExt "REGION" extVer (regionsToBinTable units regs)

------------------------------------------------------------------------
-- 3. Decode HEASARC REGION Rows Back into Typed FitsRegion Values
------------------------------------------------------------------------

decodeShapeFields : String -> List Double -> List Double -> List Double -> List Double -> Int32
                 -> Either String FitsRegion
decodeShapeFields rawShape xs ys rs angs comp =
  let trimmed = toUpper (trim rawShape)
      (isInc, baseName) = case unpack trimmed of
        ('!' :: rest) => (False, trim (pack rest))
        _             => (True, trimmed)
  in case baseName of
       "CIRCLE" => case (xs, ys, rs) of
         (x :: _, y :: _, r :: _) => Right (MkFitsRegion (RegCircle x y r) isInc comp)
         _ => Left "Malformed CIRCLE row in REGION table"
       "ANNULUS" => case (xs, ys, rs) of
         (x :: _, y :: _, r1 :: r2 :: _) => Right (MkFitsRegion (RegAnnulus x y r1 r2) isInc comp)
         _ => Left "Malformed ANNULUS row in REGION table"
       "ELLIPSE" => case (xs, ys, rs, angs) of
         (x :: _, y :: _, a :: b :: _, ang :: _) => Right (MkFitsRegion (RegEllipse x y a b ang) isInc comp)
         (x :: _, y :: _, a :: b :: _, [])       => Right (MkFitsRegion (RegEllipse x y a b 0.0) isInc comp)
         _ => Left "Malformed ELLIPSE row in REGION table"
       "BOX" => case (xs, ys, rs, angs) of
         (x :: _, y :: _, w :: h :: _, ang :: _) => Right (MkFitsRegion (RegBox x y w h ang) isInc comp)
         (x :: _, y :: _, w :: h :: _, [])       => Right (MkFitsRegion (RegBox x y w h 0.0) isInc comp)
         _ => Left "Malformed BOX row in REGION table"
       "ROTBOX" => case (xs, ys, rs, angs) of
         (x :: _, y :: _, w :: h :: _, ang :: _) => Right (MkFitsRegion (RegBox x y w h ang) isInc comp)
         _ => Left "Malformed ROTBOX row in REGION table"
       "POLYGON" =>
         if length xs >= 3 && length xs == length ys
           then Right (MkFitsRegion (RegPolygon (zip xs ys)) isInc comp)
           else Left "Malformed POLYGON row in REGION table (requires >= 3 vertices)"
       "POINT" => case (xs, ys) of
         (x :: _, y :: _) => Right (MkFitsRegion (RegPoint x y) isInc comp)
         _ => Left "Malformed POINT row in REGION table"
       "PIE" => case (xs, ys, rs, angs) of
         (x :: _, y :: _, r1 :: r2 :: _, a1 :: a2 :: _) => Right (MkFitsRegion (RegPie x y r1 r2 a1 a2) isInc comp)
         _ => Left "Malformed PIE row in REGION table"
       other => Left ("Unsupported HEASARC REGION shape: " ++ other)

-- Parse any loaded BinTable whose columns follow the HEASARC REGION schema
public export
binTableToRegions : BinTable -> Either String (List FitsRegion)
binTableToRegions (MkBinTable
  [ MkColDef _ (ColString _) _
  , MkColDef _ (ColVla ScFloat64) _
  , MkColDef _ (ColVla ScFloat64) _
  , MkColDef _ (ColVla ScFloat64) _
  , MkColDef _ (ColVla ScFloat64) _
  , MkColDef _ (ColScalar ScInt32) _
  ] rows) =
  traverse (\[sh, xs, ys, rs, angs, comp] => decodeShapeFields sh xs ys rs angs comp) rows
binTableToRegions _ =
  Left "BinTable schema does not match HEASARC REGION (SHAPE, X, Y, R, ROTANG, COMPONENT)"

------------------------------------------------------------------------
-- 4. 2D Geometric Point-in-Region Evaluator (for Spatial Masking)
------------------------------------------------------------------------

rotateOffset : (dx, dy, angDeg : Double) -> (Double, Double)
rotateOffset dx dy angDeg =
  let rad = angDeg * (pi / 180.0)
      c   = cos rad
      s   = sin rad
  in (dx * c + dy * s, negate dx * s + dy * c)

pointInPolygon : (Double, Double) -> List (Double, Double) -> Bool
pointInPolygon (px, py) verts =
  case verts of
    [] => False
    (firstV :: _) =>
      let edges = zip verts (drop 1 verts ++ [firstV])
      in foldl (toggleEdge px py) False edges
  where
    toggleEdge : Double -> Double -> Bool -> ((Double, Double), (Double, Double)) -> Bool
    toggleEdge x y inside ((x1, y1), (x2, y2)) =
      let straddles = (y1 > y) /= (y2 > y)
          xIntersect = x1 + (y - y1) * (x2 - x1) / (y2 - y1)
      in if straddles && x < xIntersect then not inside else inside

-- Test whether a 2D point (px, py) lies inside a single RegionShape
public export
atan2Deg : Double -> Double -> Double
atan2Deg y x =
  let rad = if x > 0.0 then atan (y / x)
            else if x < 0.0 && y >= 0.0 then atan (y / x) + pi
            else if x < 0.0 && y < 0.0 then atan (y / x) - pi
            else if x == 0.0 && y > 0.0 then pi / 2.0
            else if x == 0.0 && y < 0.0 then negate (pi / 2.0)
            else 0.0
      deg = rad * (180.0 / pi)
  in if deg < 0.0 then deg + 360.0 else deg

pointInShape : RegionShape -> (Double, Double) -> Bool
pointInShape (RegCircle cx cy r) (px, py) =
  let dx = px - cx
      dy = py - cy
  in dx * dx + dy * dy <= r * r
pointInShape (RegAnnulus cx cy rIn rOut) (px, py) =
  let dx = px - cx
      dy = py - cy
      d2 = dx * dx + dy * dy
  in d2 >= rIn * rIn && d2 <= rOut * rOut
pointInShape (RegEllipse cx cy a b angDeg) (px, py) =
  if a <= 0.0 || b <= 0.0
    then False
    else
      let (u, v) = rotateOffset (px - cx) (py - cy) angDeg
      in (u * u) / (a * a) + (v * v) / (b * b) <= 1.0
pointInShape (RegBox cx cy w h angDeg) (px, py) =
  let (u, v) = rotateOffset (px - cx) (py - cy) angDeg
  in abs u <= 0.5 * w && abs v <= 0.5 * h
pointInShape (RegPolygon verts) pt =
  pointInPolygon pt verts
pointInShape (RegPoint cx cy) (px, py) =
  abs (px - cx) <= 0.5 && abs (py - cy) <= 0.5
pointInShape (RegPie cx cy rIn rOut a1 a2) (px, py) =
  let dx = px - cx
      dy = py - cy
      d2 = dx * dx + dy * dy
      inRing = d2 >= rIn * rIn && d2 <= rOut * rOut
      ang    = atan2Deg dy dx
      lo     = if a1 < 0.0 then a1 + 360.0 else a1
      hi     = if a2 < 0.0 then a2 + 360.0 else a2
      inSector = if lo <= hi then ang >= lo && ang <= hi else ang >= lo || ang <= hi
  in inRing && inSector

-- Evaluate a list of HEASARC regions (union of inclusions minus any exclusions)
public export
pointInRegions : List FitsRegion -> (Double, Double) -> Bool
pointInRegions regs pt =
  let (incs, excs) = partition (.include) regs
      inAnyInc = any (\r => pointInShape r.shape pt) incs
      inAnyExc = any (\r => pointInShape r.shape pt) excs
  in inAnyInc && not inAnyExc

------------------------------------------------------------------------
-- 5. Standalone HEASARC FITS REGION File Reader & Writer
------------------------------------------------------------------------

-- Write a standalone HEASARC FITS REGION file (Primary HDU + EXTNAME = 'REGION' BINTABLE)
public export
writeRegionFile : String -> (objectName : String) -> RegionCoordUnits -> List FitsRegion -> IO (Either String ())
writeRegionFile filename objectName units regs = do
  let mef = MkMefFile objectName [regionExtension 1 units regs]
  writeFitsMef filename mef

-- Read a FITS REGION file and decode its EXTNAME = 'REGION' BINTABLE extension
public export
readRegionFile : String -> IO (Either String (List FitsRegion))
readRegionFile filename = do
  Right loaded <- readFitsMef filename
    | Left err => pure (Left err)
  case findRegionExt loaded.extensions of
    Nothing  => pure (Left ("No EXTNAME = 'REGION' BINTABLE extension found in " ++ filename))
    Just tbl => pure (binTableToRegions tbl)
  where
    findRegionExt : List LoadedExtension -> Maybe BinTable
    findRegionExt [] = Nothing
    findRegionExt (LoadedBinTableExt extName _ tbl :: rest) =
      if toUpper (trim extName) == "REGION" then Just tbl else findRegionExt rest
    findRegionExt (_ :: rest) = findRegionExt rest

