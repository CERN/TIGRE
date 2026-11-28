function CompilePCT(varargin)
% COMPILEPCT is deprecated: use Compile('pCT') instead.
%
%   The proton CT code is now a TIGRE plugin in MATLAB/Plugins/pCT. Compile it
%   from TIGRE's MATLAB folder with
%       Compile pCT                               % default intercept sizes
%       Compile('pCT','-pct_pixel',0.5)           % sizes for 0.5 mm pixels
%       Compile('pCT','-pct_intercepts',[10 220 100])
%   CompilePCT no longer asks questions: it calls Compile('pCT', ...) with
%   the same arguments. It will be removed in a future release.
%--------------------------------------------------------------------------
%--------------------------------------------------------------------------
% This file is part of the TIGRE Toolbox
%
% Copyright (c) 2015, University of Bath and
%                     CERN-European Organization for Nuclear Research
%                     All rights reserved.
%
% License:            Open Source under BSD.
%                     See the full license at
%                     https://github.com/CERN/TIGRE/blob/master/LICENSE
%
% Contact:            tigre.toolbox@gmail.com
% Codes:              https://github.com/CERN/TIGRE/
% Coded by:           Stefanie Kaser, Benjamin Kirchmayer
%--------------------------------------------------------------------------
warning('TIGRE:CompilePCT:deprecated', ...
    'CompilePCT is deprecated and will be removed; use Compile(''pCT'') instead.');
Compile('pCT', varargin{:});
end
