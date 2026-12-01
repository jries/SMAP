classdef LocMoFit_binMovie < interfaces.DialogProcessor & interfaces.SEProcessor
% Export the binned averages of LocMoFit_fitSortAverage as a movie: one frame
% per bin, shown one after the other, as a looping GIF and/or an MP4.
%
% Input: averages made by LocMoFit_fitSortAverage, in this session or loaded
% from its <name>_aligned_avg_<n>bins_sml.mat. There, bin b is centred at
% (b x spacing, spacing) nm. Each frame is the square of side 'bin spacing'
% around one bin centre, so with the fixed layout (spacing 550 nm) every frame
% shows the fitted base at its centre.
%
% Layers: every render layer that is switched on in the main window and ticked
% here (layers 1-5) is rendered with its own settings, as the main window
% renders it: its file, channels, filters, grouping, render mode, LUT, gamma and
% shift. Layers can show different averages files (e.g. different proteins
% averaged with the same fixed spacing); they are overlaid in every frame as in
% the main window.
%
% Contrast ('as displayed', default): every layer keeps the intensity scaling of
% the image now shown in the main window (its Imax, also when the layer is set
% to 'quantile'), in every frame. The movie then looks like the main window and
% the bins can be compared with each other. Render the main window first; the
% movie uses its pixel size, to which this scaling belongs. A layer that has not
% been rendered yet falls back to 'over the selected bins'.
% Contrast ('over the selected bins'): every layer's own setting (quantile or
% Imax) applied once to the strip of the selected bins, the same in every frame.
%
% Bins: tick the bins (1-10, bin 1 = leftmost) that go into the movie, in
% order; default 3-10. Ticked bins that are not in the files are left out.
% Contrast 'over the selected bins' uses the ticked bins only.
%
% Options: time per bin (1 s or 0.5 s), GIF (loops forever) and/or MP4,
% enlargement (nearest neighbour, pixels stay sharp). Every frame has a 100 nm scale bar at the
% bottom right: a white line without a label (black on a white background).
%
% Output: in the folder of the first layer's averages file (else the folder of
% the last loaded _sml.mat):
% <name>_movie_bins<bins>_<time per bin>[_layers<numbers>].gif / .mp4, with
% <bins> e.g. 3-10, or 1-3+6+8-10 when bins are skipped.
% Nothing is overwritten. The frames are shown in the results tab.

    methods
        function obj = LocMoFit_binMovie(varargin)
            obj@interfaces.DialogProcessor(varargin{:});
            obj.inputParameters = {'sr_pixrec', 'sr_layerson', 'numberOfLayers', 'lastSMLFile'};
            obj.showresults = true;
        end

        function out = run(obj, p)
            out = [];
            S = p.binSpacing;
            if ~isnumeric(S) || ~isscalar(S) || ~isfinite(S) || S <= 0
                obj.status('bin spacing must be a number in nm (550 for the fixed layout)');
                return
            end
            px = p.sr_pixrec(1);

            % layers: switched on in the main window and ticked here
            on = p.sr_layerson(:)';
            nOn = numel(on);
            ticked = false(1, 5);
            for k = 1:5
                ticked(k) = p.(sprintf('useLayer%d', k));
            end
            layers = find(on(1:min(5, nOn)) & ticked(1:min(5, nOn)));
            if any(on(6:end))
                warning('LocMoFit_binMovie:layers', 'only layers 1-5 can go into the movie; layers %s are left out', ...
                    mat2str(find(on(6:end)) + 5));
            end
            if isempty(layers)
                obj.status('no layer to render: switch a layer on in the main window and tick it here');
                return
            end

            % which bins and files each layer shows
            files = [];
            binsPresent = [];
            for k = layers
                pk = obj.getLayerParameters(k);
                if strcmp(pk.rendermode.selection, 'Other')
                    obj.status(sprintf('layer %d uses an external renderer, which the movie cannot use', k));
                    return
                end
                obj.locData.filter('channel', k, 'inlist', pk.channels);
                locs = obj.locData.getloc({'xnm', 'filenumber'}, 'layer', k);
                if isempty(locs.xnm)
                    warning('LocMoFit_binMovie:empty', 'layer %d shows no localizations', k);
                    continue
                end
                checkSpacing(double(locs.xnm), S, k);
                binsPresent = union(binsPresent, unique(round(double(locs.xnm) / S)));
                files = union(files, unique(double(locs.filenumber)), 'stable');
            end
            binsPresent = binsPresent(binsPresent >= 1);
            if isempty(binsPresent)
                obj.status('the layers show no bins');
                return
            end
            binsPresent = binsPresent(:)';
            if any(binsPresent > 10)
                warning('LocMoFit_binMovie:bins', 'the files have bins up to %d; only bins 1-10 can be ticked', max(binsPresent));
            end
            bins = find(arrayfun(@(b) p.(sprintf('bin%d', b)), 1:10) > 0);
            missing = setdiff(bins, binsPresent);
            bins = intersect(bins, binsPresent);
            bins = bins(:)';
            if ~isempty(missing)
                fprintf('LocMoFit_binMovie: ticked bin(s) %s not in the files (they have bins %s): left out\n', ...
                    binTag(missing), binTag(binsPresent));
            end
            if isempty(bins)
                obj.status(sprintf('none of the ticked bins is in the files (they have bins %s)', binTag(binsPresent)));
                return
            end

            % render every layer in every bin, with the layer's settings as in
            % the main window, without touching the main window's images
            base = cell(1, max(layers));
            raw = cell(max(layers), numel(bins));
            for k = layers
                pk = obj.getLayerParameters(k);
                pk.rangex = [];
                pk.rangey = [];
                pk.sr_layersseparate = false;
                pk.sr_plotcomposite = false;
                pk.sr_axes = [];
                pk.rotationangle = 0;
                pk.sr_plotscalebar = false;
                pk.sr_colorbarthickness = 0;
                pk.sr_plotlayernames = false;
                pk.normalizeFoV = 0;
                pk.sr_size = [S / 2, S / 2];
                base{k} = pk;
                obj.locData.filter('channel', k, 'inlist', pk.channels);
                for i = 1:numel(bins)
                    obj.status(sprintf('rendering layer %d, bin %d (%d of %d)', k, bins(i), i, numel(bins))); drawnow
                    pk.sr_pos = [bins(i) * S, S];
                    raw{k, i} = renderSMAP(obj.locData, pk, k);
                end
            end

            % contrast: one fixed Imax per layer, the same in every frame
            for k = layers
                pk = base{k};
                imax = [];
                if strcmp(p.contrast.selection, 'as displayed')
                    imax = displayedImax(obj.locData, k);
                    if isempty(imax)
                        fprintf('LocMoFit_binMovie: layer %d is not rendered in the main window: contrast over the selected bins\n', k);
                    end
                end
                if isempty(imax)
                    % the layer's own setting (quantile or Imax) on the ticked bins together
                    r = raw{k, 1};
                    h = min(cellfun(@(x) size(x.image, 1), raw(k, :)));
                    r.image = cell2mat(cellfun(@(x) x.image(1:h, :, :), raw(k, :), 'UniformOutput', false));
                    fi = drawerSMAP(r, pk);
                    imax = fi.imax;
                end
                pk.imaxtoggle = false;  % fixed Imax
                pk.imax_min = imax;
                base{k} = pk;
            end

            % one frame per bin: layers combined as in the main window
            pd = base{layers(1)};
            pd.sr_layerson = false(1, max(layers));
            pd.sr_layerson(layers) = true;
            frames = cell(1, numel(bins));
            for i = 1:numel(bins)
                lay = struct('images', cell(1, max(layers)));
                for k = layers
                    lay(k).images = struct('srimage', raw{k, i}, 'finalImages', drawerSMAP(raw{k, i}, base{k}));
                end
                im = displayerSMAP(lay, pd);
                frames{i} = im.image;
            end
            sz = cellfun(@(f) size(f, 1), frames);
            sx = cellfun(@(f) size(f, 2), frames);
            frames = cellfun(@(f) f(1:min(sz), 1:min(sx), :), frames, 'UniformOutput', false);

            % enlarge, scale bar
            enlarge = sscanf(p.enlarge.selection, '%d');
            lutWhite = obj.getPar('sr_lutwhite');  % white background in the main window
            white = ~(~isempty(lutWhite) && lutWhite);
            for i = 1:numel(frames)
                f = min(max(double(frames{i}), 0), 1);
                if enlarge > 1
                    f = imresize(f, enlarge, 'nearest');
                end
                frames{i} = im2uint8(addScaleBar(f, 100 / px * enlarge, white));
            end

            % write
            [folder, stem] = outputName(obj, files);
            dt = sscanf(p.rate.selection, '1 bin per %f');
            tag = sprintf('_movie_bins%s_%gs', binTag(bins), dt);
            if numel(layers) > 1
                tag = [tag '_layers' sprintf('%d', layers)];
            end
            base = uniqueBase(folder, [stem tag]);
            saved = {};
            if contains(p.format.selection, 'GIF')
                saved{end + 1} = writeGif(frames, fullfile(folder, [base '.gif']), dt);
            end
            if contains(p.format.selection, 'MP4')
                saved{end + 1} = writeMp4(frames, fullfile(folder, [base '.mp4']), 1 / dt);
            end
            for n = 1:numel(saved)
                fprintf('LocMoFit_binMovie: saved %s\n', saved{n});
            end

            % show the frames
            ax = obj.initaxis('frames');
            gap = 255 * ones(size(frames{1}, 1), max(2, round(size(frames{1}, 2) / 50)), 3, 'uint8');
            strip = frames{1};
            for i = 2:numel(frames)
                strip = [strip gap frames{i}]; %#ok<AGROW>
            end
            image(ax, strip);
            axis(ax, 'image');
            axis(ax, 'off');
            title(ax, sprintf('bins %s, %g s per bin, layers %s, %g nm pixels x %d', binTag(bins), dt, ...
                mat2str(layers), px, enlarge), 'Interpreter', 'none');
            obj.status(sprintf('saved %d frames (bins %s) as %s', numel(frames), binTag(bins), strjoin(saved, ' and ')));
            out.files = saved;
            out.bins = bins;
            out.layers = layers;
            out.frameSize = size(frames{1});
            out.frames = frames;  % RGB uint8, as written (before GIF colour reduction)
        end

        function pard = guidef(obj)
            pard = guidef(obj);
        end
    end
end


function s = binTag(bins)
% 3-10, or 1-3+6+8-10 when bins are skipped
parts = {};
i = 1;
while i <= numel(bins)
    j = i;
    while j < numel(bins) && bins(j + 1) == bins(j) + 1
        j = j + 1;
    end
    if j > i
        parts{end + 1} = sprintf('%d-%d', bins(i), bins(j)); %#ok<AGROW>
    else
        parts{end + 1} = sprintf('%d', bins(i)); %#ok<AGROW>
    end
    i = j + 1;
end
s = strjoin(parts, '+');
end

function imax = displayedImax(locData, k)
% The intensity scaling of layer k in the main window's current image.
imax = [];
try
    v = locData.layer(k).images.finalImages.imax;
    if isnumeric(v) && isscalar(v) && isfinite(v) && v > 0
        imax = v;
    end
catch
end
end

function img = addScaleBar(img, lenPx, white)
% A horizontal line of lenPx pixels at the bottom right, no label.
[h, w, ~] = size(img);
lenPx = round(lenPx);
thick = max(2, round(lenPx / 15));
margin = max(3, round(0.05 * min(h, w)));
x2 = w - margin;
x1 = max(1, x2 - lenPx + 1);
y2 = h - margin;
y1 = max(1, y2 - thick + 1);
img(y1:y2, x1:x2, :) = double(white);
end

function checkSpacing(x, S, k)
% Bin b is centred at b x S: warn when the layer's localizations are not.
b = round(x / S);
dx = x - b * S;
ub = unique(b);
med = arrayfun(@(u) median(dx(b == u)), ub);
[worst, i] = max(abs(med));
if worst > 0.15 * S
    warning('LocMoFit_binMovie:spacing', ['layer %d: bin %d lies %.0f nm off its centre at %g x %g nm. Is this an averages file ' ...
        'of LocMoFit_fitSortAverage, and is the bin spacing right? Its localizations repeat about every %.1f nm.'], ...
        k, ub(i), med(i), ub(i), S, estimateSpacing(x));
end
end

function S = estimateSpacing(x)
% The period of the bins: the spacing at which x / S is closest to whole numbers.
x = double(x(:));
if numel(x) > 20000
    x = x(round(linspace(1, numel(x), 20000)));
end
cand = 150:1:min(2500, max(x));
if isempty(cand), S = NaN; return, end
R = arrayfun(@(c) abs(mean(exp(2i * pi * x / c))), cand);
[~, i] = max(R);
fine = cand(i) - 1:0.05:cand(i) + 1;
R = arrayfun(@(c) abs(mean(exp(2i * pi * x / c))), fine);
[~, i] = max(R);
S = fine(i);
end

function [folder, stem] = outputName(obj, files)
% Folder and name of the first layer's file; a file made in this session has
% no folder: then the folder of the last loaded _sml.mat.
folder = '';
stem = 'averages';
if ~isempty(files)
    name = obj.locData.files.file(files(1)).name;
    [folder, stem] = fileparts(name);
    stem = regexprep(stem, '_sml$', '');
end
if isempty(folder) || ~isfolder(folder)
    last = obj.getPar('lastSMLFile');
    if ~isempty(last) && ischar(last)
        folder = fileparts(last);
    end
end
if isempty(folder) || ~isfolder(folder)
    folder = pwd;
end
end

function base = uniqueBase(folder, base0)
% base0, or base0_2, base0_3, ... so that no .gif or .mp4 is overwritten
base = base0;
k = 1;
while isfile(fullfile(folder, [base '.gif'])) || isfile(fullfile(folder, [base '.mp4']))
    k = k + 1;
    base = sprintf('%s_%d', base0, k);
end
end

function file = writeGif(frames, file, dt)
% GIF has 256 colours: one colour map for all frames, and error diffusion
% (dithering), which keeps the brightness (without it, dim areas came out
% about 5 % brighter). Uniform background stays uniform.
[~, map] = rgb2ind(cat(1, frames{:}), 256, 'nodither');
for i = 1:numel(frames)
    A = rgb2ind(frames{i}, map, 'dither');
    if i == 1
        imwrite(A, map, file, 'gif', 'LoopCount', Inf, 'DelayTime', dt);
    else
        imwrite(A, map, file, 'gif', 'WriteMode', 'append', 'DelayTime', dt);
    end
end
end

function file = writeMp4(frames, file, fps)
% The H.264 encoder on macOS garbles frames (sheared, with stripes) whose width
% is not a multiple of 16, e.g. 1100 px (2 nm pixels, 4x). So every frame is
% padded to a multiple of 16 in both directions, evenly on all sides, with the
% background colour (the top-left pixel), which keeps the bin centred.
[h, w, ~] = size(frames{1});
H = 16 * ceil(h / 16);
W = 16 * ceil(w / 16);
top = floor((H - h) / 2);
left = floor((W - w) / 2);
v = VideoWriter(file, 'MPEG-4');
v.FrameRate = fps;
v.Quality = 100;
open(v);
c = onCleanup(@() close(v));
for i = 1:numel(frames)
    f = frames{i};
    canvas = repmat(f(1, 1, :), H, W);
    canvas(top + (1:h), left + (1:w), :) = f;
    writeVideo(v, canvas);
end
end


function pard = guidef(obj)
pard.tBins.object = struct('String', 'bins', 'Style', 'text');
pard.tBins.position = [1, 1];
pard.tBins.Width = 1;
for b = 1:10
    f = sprintf('bin%d', b);
    pard.(f).object = struct('String', num2str(b), 'Style', 'checkbox', 'Value', double(b >= 3));
    pard.(f).position = [1 + (b > 5), 2 + mod(b - 1, 5) * 0.5];
    pard.(f).Width = 0.5;
    pard.(f).TooltipString = sprintf(['Bin %d goes into the movie if ticked (bin 1 is the leftmost bin of the averages file). ' ...
        'The ticked bins are shown in order; ticked bins that are not in the files are left out.'], b);
end

pard.tRate.object = struct('String', 'speed', 'Style', 'text');
pard.tRate.position = [3, 1];
pard.tRate.Width = 1;
pard.rate.object = struct('String', {{'1 bin per 1 s', '1 bin per 0.5 s'}}, 'Style', 'popupmenu', 'Value', 1);
pard.rate.position = [3, 2];
pard.rate.Width = 1.4;
pard.format.object = struct('String', {{'GIF', 'MP4', 'GIF and MP4'}}, 'Style', 'popupmenu', 'Value', 1);
pard.format.position = [3, 3.4];
pard.format.Width = 1.1;
pard.format.TooltipString = 'GIF: loops forever (slides, web). MP4: plays once (video players).';

pard.tLayers.object = struct('String', 'layers', 'Style', 'text');
pard.tLayers.position = [4, 1];
pard.tLayers.Width = 1;
for k = 1:5
    f = sprintf('useLayer%d', k);
    pard.(f).object = struct('String', num2str(k), 'Style', 'checkbox', 'Value', 1);
    pard.(f).position = [4, 2 + (k - 1) * 0.5];
    pard.(f).Width = 0.5;
    pard.(f).TooltipString = sprintf(['Layer %d goes into the movie if it is also switched on in the main window, ' ...
        'with its file, channels, filters, LUT and contrast.'], k);
end

pard.tContrast.object = struct('String', 'contrast', 'Style', 'text');
pard.tContrast.position = [5, 1];
pard.tContrast.Width = 1;
pard.contrast.object = struct('String', {{'as displayed', 'over the selected bins'}}, 'Style', 'popupmenu', 'Value', 1);
pard.contrast.position = [5, 2];
pard.contrast.Width = 2;
pard.contrast.TooltipString = sprintf(['as displayed: every layer keeps the intensity scaling of the main window''s image, in every frame ' ...
    '(render the main window first).\nover the selected bins: every layer''s own setting (quantile or Imax) applied to the ticked bins together.\n' ...
    'Both use the same scaling for every frame, so the bins can be compared.']);

pard.tSpacing.object = struct('String', 'bin spacing (nm)', 'Style', 'text');
pard.tSpacing.position = [6, 1];
pard.tSpacing.Width = 1;
pard.binSpacing.object = struct('String', '550', 'Style', 'edit');
pard.binSpacing.position = [6, 2];
pard.binSpacing.Width = 0.6;
pard.binSpacing.TooltipString = ['Distance between bin centres in the averages file (LocMoFit_fitSortAverage: 550 nm in the fixed layout). ' ...
    'Every frame is a square of this size around one bin.'];
pard.tEnlarge.object = struct('String', 'enlarge', 'Style', 'text');
pard.tEnlarge.position = [6, 2.8];
pard.tEnlarge.Width = 0.6;
pard.enlarge.object = struct('String', {{'1x', '2x', '3x', '4x'}}, 'Style', 'popupmenu', 'Value', 2);
pard.enlarge.position = [6, 3.4];
pard.enlarge.Width = 0.6;
pard.enlarge.TooltipString = 'Enlarge the frames (nearest neighbour, pixels stay sharp). The pixel size is the main window''s.';

pard.tScale.object = struct('String', 'Scale bar: 100 nm, white line, bottom right, no label.', 'Style', 'text');
pard.tScale.position = [7, 1];
pard.tScale.Width = 4;

pard.plugininfo.name = 'LocMoFit_binMovie';
pard.plugininfo.type = 'ROI_Analyze';
pard.plugininfo.description = ['Export the binned averages of LocMoFit_fitSortAverage as a movie (GIF and/or MP4): one frame per bin, ' ...
    'for the ticked bins (1-10), 1 s or 0.5 s per bin. Layers 1-5 that are switched on are rendered with their own file, ' ...
    'filters, LUT and contrast as in the main window. Each frame is a square of the bin spacing around one bin, with a ' ...
    '100 nm scale bar (white line, no label). Saved next to the averages file.'];
end
