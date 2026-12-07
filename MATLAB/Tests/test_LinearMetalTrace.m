function test_LinearMetalTrace()
% CPU-only reference for LI-MAR on separate views and on a curved profile.
p=repmat(single(0:7),[3,1,2]);
p(:,:,2)=10-2*p(:,:,2);
trace=false(size(p));
trace(1,[1,3,4,8],1)=true;
trace(2,:,1)=true;
trace(1,[2,5,6],2)=true;
broken=p;
broken(trace)=NaN;
expected=trace;
expected(1,[1,8],1)=false;
expected(2,:,1)=false;
[out,filled]=LinearMetalTrace(broken,trace);
assert(isa(out,'single'));
assert(isequal(filled,expected));
assert(isequal(out(~trace),p(~trace)));
assert(max(abs(out(filled)-p(filled))) < 1e-6);
assert(all(isnan(out(trace & ~filled))));
q=(0:4).^2;
[out,filled]=LinearMetalTrace(q,logical([0 1 1 1 0]));
assert(isequal(out-q,[0 3 4 3 0]) && isequal(filled,logical([0 1 1 1 0])));
end
