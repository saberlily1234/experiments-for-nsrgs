function available = hasManopt()
%HASMANOPT Check for the two Manopt functions used by RTR.
available = ~isempty(which('stiefelfactory')) && ~isempty(which('trustregions'));
end
