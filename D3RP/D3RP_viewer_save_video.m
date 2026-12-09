function num_frames = D3RP_viewer_save_video(file_name, quantity_key, item_indices, time_indices, D3RP_sol, conditions, rates, plot_view, frame_rate, accumulate)
% Saves an animation of D3RP_viewer_plot.m (same first arguments) with one
% frame per output time in time_indices.  Each frame shows the selected
% curves at that time, or with accumulate = true at every output time up
% to it (colored by time).  The axis limits are fixed over all frames.
% Frames are drawn on an off-screen figure of plot_view.figure_size_px pixels.
%   frame_rate  frames per second
% The format follows the extension of file_name: .mp4 (MPEG-4; MATLAB on
% Windows and macOS), .avi (Motion JPEG AVI) or .gif (animated GIF).
% Returns the number of frames written.
[~, ~, extension] = fileparts(file_name);
extension = lower(extension);
isGif = strcmp(extension, '.gif');
switch extension
    case '.mp4'
        profile = 'MPEG-4';
    case '.avi'
        profile = 'Motion JPEG AVI';
    case '.gif'
        profile = '';
    otherwise
        error('D3RP_viewer_save_video: unsupported video format %s (use .mp4, .avi or .gif)', extension)
end
time_indices = time_indices(:)';
frame_plot_view = plot_view;
[frame_plot_view.x_limits, frame_plot_view.y_limits] = D3RP_viewer_limits(quantity_key, item_indices, time_indices, D3RP_sol, rates, plot_view);
figure_handle = figure('Visible', 'off', 'Units', 'pixels', 'Position', [50 50 plot_view.figure_size_px], 'Color', [1 1 1], 'PaperPositionMode', 'auto');
cleanup = onCleanup(@() local_close(figure_handle));
axes_handle = axes('Parent', figure_handle);
writer = [];
if ~isGif
    writer = VideoWriter(file_name, profile);
    writer.FrameRate = frame_rate;
    open(writer);
end
frame_size = [];
num_frames = numel(time_indices);
for n = 1:num_frames
    frame_times = time_indices(n);
    if accumulate
        frame_times = time_indices(1:n);
    end
    D3RP_viewer_plot(axes_handle, quantity_key, item_indices, frame_times, D3RP_sol, conditions, rates, frame_plot_view);
    drawnow;
    image_data = local_capture(figure_handle, plot_view.resolution_dpi);
    if isempty(frame_size)
        % even sizes for the video codecs
        frame_size = 2*floor([size(image_data, 1) size(image_data, 2)]/2);
    end
    image_data = local_fit(image_data, frame_size);
    if isGif
        [indexed_image, color_map] = local_indexed(image_data);
        if n == 1
            imwrite(indexed_image, color_map, file_name, 'gif', 'LoopCount', Inf, 'DelayTime', 1/frame_rate);
        else
            imwrite(indexed_image, color_map, file_name, 'gif', 'WriteMode', 'append', 'DelayTime', 1/frame_rate);
        end
    else
        writeVideo(writer, image_data);
    end
end
if ~isGif
    close(writer);
end
end

function image_data = local_capture(figure_handle, resolution_dpi)
% the figure as an RGB image (uint8)
try
    image_data = print(figure_handle, '-RGBImage', sprintf('-r%d', resolution_dpi));
catch
    frame = getframe(figure_handle);
    image_data = frame.cdata;
end
end

function [indexed_image, color_map] = local_indexed(image_data)
% at most 256 colors for GIF: MATLAB's minimum-variance quantization, else
% (Octave) a uniform 6 x 6 x 6 color cube
try
    [indexed_image, color_map] = rgb2ind(image_data, 256);
catch
    levels = round(double(image_data)/51);
    indexed_image = uint8(levels(:, :, 1)*36 + levels(:, :, 2)*6 + levels(:, :, 3));
    % row 36*red + 6*green + blue + 1 (blue varies fastest)
    [blue_level, green_level, red_level] = ndgrid(0:5, 0:5, 0:5);
    color_map = [red_level(:) green_level(:) blue_level(:)]/5;
end
end

function image_data = local_fit(image_data, frame_size)
% crop or pad (white) to frame_size, so every frame has the size of the first
num_rows = min(size(image_data, 1), frame_size(1));
num_columns = min(size(image_data, 2), frame_size(2));
fitted = 255*ones(frame_size(1), frame_size(2), 3, 'uint8');
fitted(1:num_rows, 1:num_columns, :) = image_data(1:num_rows, 1:num_columns, :);
image_data = fitted;
end

function local_close(figure_handle)
if ishandle(figure_handle)
    close(figure_handle);
end
end
