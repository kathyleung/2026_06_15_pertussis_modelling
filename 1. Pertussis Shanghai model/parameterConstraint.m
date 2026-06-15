function [c, ceq] = parameterConstraint(x0)

% pAsym
pAsym = x0(21:24);
c = [...
    pAsym(1)-pAsym(2),...
    pAsym(2)-pAsym(3),...
    pAsym(3)-pAsym(4)];

ceq = [];

end

