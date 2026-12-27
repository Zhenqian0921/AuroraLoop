function s=M02(n,t)
% 薄板，n 为每边格数，t 单位 m
if nargin<1, n=40; end
if nargin<2, t=.003; end
s=plate(n,1,t,true,.04);
end
