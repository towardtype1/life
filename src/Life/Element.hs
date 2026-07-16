module Life.Element
  ( Element (..)
  , symbol
  , atomicNumber
  , atomicWeight
  , valences
  , allElements
  ) where

data Element = C | H | N | O | P | S
  deriving (Eq, Ord, Show, Enum, Bounded)

allElements :: [Element]
allElements = [minBound .. maxBound]

symbol :: Element -> String
symbol C = "C"
symbol H = "H"
symbol N = "N"
symbol O = "O"
symbol P = "P"
symbol S = "S"

atomicNumber :: Element -> Int
atomicNumber H = 1
atomicNumber C = 6
atomicNumber N = 7
atomicNumber O = 8
atomicNumber P = 15
atomicNumber S = 16

atomicWeight :: Element -> Double
atomicWeight H = 1.008
atomicWeight C = 12.011
atomicWeight N = 14.007
atomicWeight O = 15.999
atomicWeight P = 30.974
atomicWeight S = 32.06

valences :: Element -> [Int]
valences H = [1]
valences C = [4]
valences N = [3]
valences O = [2]
valences P = [3, 5]
valences S = [2, 4, 6]
