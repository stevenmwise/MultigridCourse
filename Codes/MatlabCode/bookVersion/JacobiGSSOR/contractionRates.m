function rate = contractionRates(errVals,kStop)

% Fit each history independently. NaN means no usable three-point fit.
validateattributes(kStop,{'numeric'},{'vector','integer','nonnegative',...
                                      'finite','numel',size(errVals,2),...
                                      '<=',size(errVals,1)});
rate = NaN(numel(kStop),1);
for i = 1:numel(kStop)
  % Use the half, three-quarter and final indices of a multiple of four.
  last = kStop(i)-mod(kStop(i),4);
  if last < 4
    continue
  end
  kv = [last/2;3*last/4;last];
  samples = errVals(kv,i);
  if all(isfinite(samples) & samples > 0)
    p1 = polyfit(kv,log(samples),1);
    rate(i) = exp(p1(1));
  end
end

end
