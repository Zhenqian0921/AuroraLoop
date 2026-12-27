function s=M06(K,total)
% K 用 kPa/(L/min)^2，公共节点，正向流动
if nargin<1, K=[16 1]*3; end
if nargin<2, total=10; end
validateattributes(K,{'numeric'},{'vector','positive','finite'})
assert(total>0)
s.Keq=1/sum(1./sqrt(K))^2;
s.dp=s.Keq*total^2;
s.q=sqrt(s.dp./K);
s.balance=sum(s.q)-total;
end
