function inVal = limitValues(inVal, maxVal, minVal)
if nargin < 2
    maxVal = 50;
end
if nargin < 3
    minVal = -maxVal;
end
inVal(inVal > maxVal) = maxVal;
inVal(inVal < minVal) = minVal;
end