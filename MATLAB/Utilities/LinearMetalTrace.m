function [corrected, filled] = LinearMetalTrace(proj, trace)
%LINEARMETALTRACE Fill bracketed CT metal-trace gaps along detector rows.
%   [CORRECTED, FILLED] = LINEARMETALTRACE(PROJ, TRACE) takes real
%   single/double log projections in (v,u,angle) order and a logical
%   array of the same size, with true marking unreliable samples.
%   CORRECTED preserves the precision of PROJ and FILLED marks exactly
%   the replacements. TRACE & ~FILLED marks unresolved samples.
%
%   Each gap is interpolated from its two original adjacent measured
%   bins, assuming equally spaced samples along u. No extrapolation is
%   performed at the detector edges. Unmasked input must be finite.
%   This is the LI-MAR interpolation step, not metal segmentation or a
%   complete MAR method. See Kalender et al., Radiology 164 (1987),
%   doi:10.1148/radiology.164.2.3602406.

    if isempty(proj) || ndims(proj) > 3 || ~isreal(proj) || issparse(proj) || ...
            ~(isa(proj,'single') || isa(proj,'double'))
        error('TIGRE:LinearMetalTrace:Projection', ...
            'proj must be a nonempty single or double 2-D or 3-D array');
    end
    if ~islogical(trace) || issparse(trace) || ~isequal(size(trace),size(proj))
        error('TIGRE:LinearMetalTrace:Trace', ...
            'trace must be a logical array with the same size as proj');
    end

    corrected=proj;
    filled=false(size(proj));
    width=size(proj,2);
    for view=1:size(proj,3)
        for v=1:size(proj,1)
            bad=trace(v,:,view);
            row=proj(v,:,view);
            if any(~isfinite(row) & ~bad)
                error('TIGRE:LinearMetalTrace:Nonfinite', ...
                    'unmasked projection samples must be finite');
            end
            if ~any(bad)
                continue
            end
            boundaries=find(diff(double([false, bad, false])));
            for k=1:2:numel(boundaries)
                first=boundaries(k);
                stop=boundaries(k+1);
                if first==1 || stop>width
                    continue
                end
                t=(1:stop-first)/(stop-first+1);
                corrected(v,first:stop-1,view)=(1-t)*double(row(first-1))+t*double(row(stop));
                filled(v,first:stop-1,view)=true;
            end
        end
    end
end
