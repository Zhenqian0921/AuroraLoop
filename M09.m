function s=M09()
% 各转速下反求满足结温上限的最小面积，再比较等效质量
s.speed=(.5:.01:2.5)'; s.A=zeros(size(s.speed)); s.mass=s.A; s.peak=s.A;
for i=1:numel(s.speed)
    p=M07(s.speed(i));
    target=p.mean+85-max(p.junction);
    s.A(i)=(8000+p.pump)/(.9*5.670374419e-8*(target+273.15)^4);
    r=M07(s.speed(i),32*ones(1,8),8000,s.A(i));
    s.mass(i)=5*s.A(i)+.03*r.pump;
    s.peak(i)=max(r.junction);
end
[s.minimum,s.idx]=min(s.mass);
end
