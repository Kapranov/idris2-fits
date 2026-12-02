module Data.FITS.Types

import Data.Bits
import Data.List
import Data.Maybe
import Data.Vect

------------------------------------------------------------------------
-- 1. Image Pixel Types (BITPIX = 8, 16, 32, -32, -64)
------------------------------------------------------------------------

public export
data BitPix : Type -> Type where
  UInt8   : BitPix Bits8    -- BITPIX = 8
  UInt16  : BitPix Bits16   -- BITPIX = 16  (BSCALE=1, BZERO=32768)
  UInt32  : BitPix Bits32   -- BITPIX = 32  (BSCALE=1, BZERO=2147483648)
  Float32 : BitPix Double   -- BITPIX = -32 (IEEE 754 single precision)
  Float64 : BitPix Double   -- BITPIX = -64 (IEEE 754 double precision)

public export
bitpixCode : BitPix a -> String
bitpixCode UInt8   = "8"
bitpixCode UInt16  = "16"
bitpixCode UInt32  = "32"
bitpixCode Float32 = "-32"
bitpixCode Float64 = "-64"

public export
bytesPerPixel : BitPix a -> Int
bytesPerPixel UInt8   = 1
bytesPerPixel UInt16  = 2
bytesPerPixel UInt32  = 4
bytesPerPixel Float32 = 4
bytesPerPixel Float64 = 8

------------------------------------------------------------------------
-- 2. 2D World Coordinate System (WCS) & TAN-SIP Distortion Types
------------------------------------------------------------------------

public export
data WcsTransform
  = CdeltScale Double Double
  | CdMatrix Double Double Double Double

public export
record SipCoeffs where
  constructor MkSipCoeffs
  aOrder  : Nat
  bOrder  : Nat
  aTerms  : List (Nat, Nat, Double)
  bTerms  : List (Nat, Nat, Double)
  apOrder : Nat
  bpOrder : Nat
  apTerms : List (Nat, Nat, Double)
  bpTerms : List (Nat, Nat, Double)

public export
record Wcs2D where
  constructor MkWcs2D
  ctype1    : String
  ctype2    : String
  crpix1    : Double
  crpix2    : Double
  crval1    : Double
  crval2    : Double
  transform : WcsTransform
  cunit1    : String
  cunit2    : String
  radesys   : String
  equinox   : Double
  sip       : Maybe SipCoeffs

------------------------------------------------------------------------
-- 3. Dependent 2D Image Container
------------------------------------------------------------------------

public export
record FitsImage (width : Nat) (height : Nat) (a : Type) where
  constructor MkFitsImage
  format : BitPix a
  object : String
  bunit  : Maybe String
  wcs    : Maybe Wcs2D
  pixels : Vect height (Vect width a)

public export
data AnyFitsImage : Type where
  MkAnyFitsImage : {w, h : Nat} -> {a : Type} -> FitsImage w h a -> AnyFitsImage

public export
toDoubleGrid : {w, h : Nat} -> BitPix a -> Vect h (Vect w a) -> Vect h (Vect w Double)
toDoubleGrid UInt8   g = map (map cast) g
toDoubleGrid UInt16  g = map (map cast) g
toDoubleGrid UInt32  g = map (map cast) g
toDoubleGrid Float32 g = g
toDoubleGrid Float64 g = g

------------------------------------------------------------------------
-- 4. Schema-Typed BINTABLE (Scalar, Vector, 1P VLA, & 1Q VLA64)
------------------------------------------------------------------------

public export
data ScalarFormat : Type where
  ScBool    : ScalarFormat  -- 'L' (1 byte: 'T' or 'F')
  ScUInt8   : ScalarFormat  -- 'B' (1 byte unsigned)
  ScInt16   : ScalarFormat  -- 'I' (2 bytes signed BE)
  ScInt32   : ScalarFormat  -- 'J' (4 bytes signed BE)
  ScInt64   : ScalarFormat  -- 'K' (8 bytes signed BE)
  ScFloat32 : ScalarFormat  -- 'E' (4 bytes IEEE 754 float32 BE)
  ScFloat64 : ScalarFormat  -- 'D' (8 bytes IEEE 754 float64 BE)

public export
ScalarType : ScalarFormat -> Type
ScalarType ScBool    = Bool
ScalarType ScUInt8   = Bits8
ScalarType ScInt16   = Int16
ScalarType ScInt32   = Int32
ScalarType ScInt64   = Int64
ScalarType ScFloat32 = Double
ScalarType ScFloat64 = Double

public export
data ColFormat : Type where
  ColScalar : ScalarFormat -> ColFormat
  ColVec    : (n : Nat) -> ScalarFormat -> ColFormat
  ColVla    : ScalarFormat -> ColFormat          -- TFORM = '1P<T>(maxLen)'
  ColVla64  : ScalarFormat -> ColFormat          -- TFORM = '1Q<T>(maxLen)'
  ColString : (len : Nat) -> ColFormat
  ColCutout : (width : Nat) -> (height : Nat) -> ScalarFormat -> ColFormat

public export
ColBool, ColUInt8, ColInt16, ColInt32, ColInt64, ColFloat32, ColFloat64 : ColFormat
ColBool    = ColScalar ScBool
ColUInt8   = ColScalar ScUInt8
ColInt16   = ColScalar ScInt16
ColInt32   = ColScalar ScInt32
ColInt64   = ColScalar ScInt64
ColFloat32 = ColScalar ScFloat32
ColFloat64 = ColScalar ScFloat64

public export
ColType : ColFormat -> Type
ColType (ColScalar sc)      = ScalarType sc
ColType (ColVec n sc)       = Vect n (ScalarType sc)
ColType (ColVla sc)         = List (ScalarType sc)
ColType (ColVla64 sc)       = List (ScalarType sc)
ColType (ColString len)     = String
ColType (ColCutout w h fmt) = Vect h (Vect w (ScalarType fmt))

public export
record ColDef where
  constructor MkColDef
  name : String
  fmt  : ColFormat
  unit : Maybe String

public export
data BinRow : List ColDef -> Type where
  Nil  : BinRow []
  (::) : ColType col.fmt -> BinRow cols -> BinRow (col :: cols)

public export
record BinTable where
  constructor MkBinTable
  schema : List ColDef
  rows   : List (BinRow schema)

------------------------------------------------------------------------
-- 5. Schema-Typed FITS ASCII TABLE (XTENSION = 'TABLE')
------------------------------------------------------------------------

public export
data AsciiFormat : Type where
  AsciiStr   : (width : Nat) -> AsciiFormat
  AsciiInt   : (width : Nat) -> AsciiFormat
  AsciiFixed : (width : Nat) -> (decimals : Nat) -> AsciiFormat
  AsciiExp32 : (width : Nat) -> (decimals : Nat) -> AsciiFormat
  AsciiExp64 : (width : Nat) -> (decimals : Nat) -> AsciiFormat

public export
AsciiType : AsciiFormat -> Type
AsciiType (AsciiStr _)     = String
AsciiType (AsciiInt _)     = Int64
AsciiType (AsciiFixed _ _) = Double
AsciiType (AsciiExp32 _ _) = Double
AsciiType (AsciiExp64 _ _) = Double

public export
asciiFieldWidth : AsciiFormat -> Nat
asciiFieldWidth (AsciiStr w)     = w
asciiFieldWidth (AsciiInt w)     = w
asciiFieldWidth (AsciiFixed w _) = w
asciiFieldWidth (AsciiExp32 w _) = w
asciiFieldWidth (AsciiExp64 w _) = w

public export
record AsciiColDef where
  constructor MkAsciiColDef
  name : String
  fmt  : AsciiFormat
  unit : Maybe String

namespace AsciiRow
  public export
  data AsciiRow : List AsciiColDef -> Type where
    Nil  : AsciiRow []
    (::) : AsciiType col.fmt -> AsciiRow cols -> AsciiRow (col :: cols)

public export
record AsciiTable where
  constructor MkAsciiTable
  schema : List AsciiColDef
  rows   : List (AsciiRow schema)

------------------------------------------------------------------------
-- 6. Dependent 3D Spectral / IFU Data Cube (NAXIS = 3)
------------------------------------------------------------------------

public export
record SpectralAxis where
  constructor MkSpectralAxis
  ctype3 : String   -- e.g. "WAVE", "FREQ", "VRAD", "BAND"
  crpix3 : Double   -- 1-based reference spectral channel
  crval3 : Double   -- World spectral coordinate at CRPIX3
  cdelt3 : Double   -- Spectral step per channel
  cunit3 : String   -- e.g. "Angstrom", "Hz", "km/s"

public export
record FitsCube (width : Nat) (height : Nat) (depth : Nat) (a : Type) where
  constructor MkFitsCube
  format   : BitPix a
  object   : String
  bunit    : Maybe String
  wcs2d    : Maybe Wcs2D
  spectral : Maybe SpectralAxis
  slices   : Vect depth (Vect height (Vect width a))

public export
data AnyFitsCube : Type where
  MkAnyFitsCube : {w, h, d : Nat} -> {a : Type} -> FitsCube w h d a -> AnyFitsCube

-- Compute spectral world coordinate for a 0-based channel index k
public export
channelCoord : SpectralAxis -> Nat -> Double
channelCoord sp k =
  sp.crval3 + (cast (S k) - sp.crpix3) * sp.cdelt3

-- Extract a single 2D FitsImage slice at channel index k from a 3D FitsCube
public export
extractCubeSlice : {w, h, d : Nat} -> Fin d -> FitsCube w h d a -> FitsImage w h a
extractCubeSlice chIdx cube = MkFitsImage
  { format = cube.format
  , object = cube.object
  , bunit  = cube.bunit
  , wcs    = cube.wcs2d
  , pixels = index chIdx cube.slices
  }

-- Collapse a 3D FitsCube along the spectral axis into a white-light 2D FitsImage (Float64)
public export
collapseCubeSum : {w, h, d : Nat} -> FitsCube w h d a -> FitsImage w h Double
collapseCubeSum {w} {h} cube =
  let zeroGrid : Vect h (Vect w Double) = replicate h (replicate w 0.0)
      addGrids : Vect h (Vect w Double) -> Vect h (Vect w Double) -> Vect h (Vect w Double)
      addGrids = zipWith (zipWith (+))
      summedGrid = foldl addGrids zeroGrid (map (toDoubleGrid cube.format) cube.slices)
  in MkFitsImage Float64 cube.object cube.bunit cube.wcs2d summedGrid

------------------------------------------------------------------------
-- 7. Multi-Extension FITS (MEF) & Tile-Compression Types
------------------------------------------------------------------------

public export
data MefExtension : Type where
  ImageExt      : {w, h : Nat} -> {a : Type}
               -> (extName : String)
               -> (extVer  : Int)
               -> FitsImage w h a
               -> MefExtension
  CubeExt       : {w, h, d : Nat} -> {a : Type}
               -> (extName : String)
               -> (extVer  : Int)
               -> FitsCube w h d a
               -> MefExtension
  BinTableExt   : (extName : String)
               -> (extVer  : Int)
               -> BinTable
               -> MefExtension
  AsciiTableExt : (extName : String)
               -> (extVer  : Int)
               -> AsciiTable
               -> MefExtension

public export
record MefFile where
  constructor MkMefFile
  primaryObject : String
  extensions    : List MefExtension

public export
data LoadedExtension : Type where
  LoadedImageExt      : (extName : String) -> (extVer : Int) -> AnyFitsImage -> LoadedExtension
  LoadedCubeExt       : (extName : String) -> (extVer : Int) -> AnyFitsCube -> LoadedExtension
  LoadedBinTableExt   : (extName : String) -> (extVer : Int) -> BinTable -> LoadedExtension
  LoadedAsciiTableExt : (extName : String) -> (extVer : Int) -> AsciiTable -> LoadedExtension

public export
record LoadedMef where
  constructor MkLoadedMef
  primaryObject : String
  extensions    : List LoadedExtension

public export
data CompressionType : Type where
  Rice1 : (blockSize : Nat) -> CompressionType
  Gzip1 : CompressionType

------------------------------------------------------------------------
-- 8. TDIMn BINTABLE Multi-Dimensional Cutout Helper
------------------------------------------------------------------------

-- Emit FITS Standard §7.3.2 TDIMn string '(width,height)' for 2D cutout columns
public export
tdimCode : ColFormat -> Maybe String
tdimCode (ColCutout w h _) = Just ("(" ++ show w ++ "," ++ show h ++ ")")
tdimCode _                 = Nothing

------------------------------------------------------------------------
-- 9. Reader bitPixFromCode bp
------------------------------------------------------------------------

public export
data AnyBitPix : Type where
  MkAnyBitPix : {a : Type} -> BitPix a -> AnyBitPix

public export
bitPixFromCode : Int -> Maybe AnyBitPix
bitPixFromCode 8     = Just (MkAnyBitPix UInt8)
bitPixFromCode 16    = Just (MkAnyBitPix UInt16)
bitPixFromCode 32    = Just (MkAnyBitPix UInt32)
bitPixFromCode (-32) = Just (MkAnyBitPix Float32)
bitPixFromCode (-64) = Just (MkAnyBitPix Float64)
bitPixFromCode _     = Nothing
