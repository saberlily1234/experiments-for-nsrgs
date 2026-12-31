function available = hasManopt()
%HASMANOPT Check whether the Manopt functions used by RTR are on the path.
available = ~isempty(which('stiefelfactory')) && ~isempty(which('trustregions'));
end
