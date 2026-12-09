function D3RP_viewer_save_image(file_name, quantity_key, item_indices, time_indices, D3RP_sol, conditions, rates, plot_view)
% Saves one plot of D3RP_viewer_plot.m (same arguments) as an image, drawn
% on an off-screen figure of plot_view.figure_size_px ([width height] in pixels)
% at plot_view.resolution_dpi.  The format follows the extension of file_name:
% .png, .jpg, .tif, .pdf, .eps, .svg or .fig.
[~, ~, extension] = fileparts(file_name);
extension = lower(extension);
formats = {'.png', '-dpng'; '.jpg', '-djpeg'; '.jpeg', '-djpeg'; '.tif', '-dtiff'; '.tiff', '-dtiff'; '.pdf', '-dpdf'; '.eps', '-depsc'; '.svg', '-dsvg'; '.fig', ''};
row = find(strcmp(formats(:, 1), extension), 1);
if isempty(row)
    error('D3RP_viewer_save_image: unsupported image format %s (use .png, .jpg, .tif, .pdf, .eps, .svg or .fig)', extension)
end
figure_handle = figure('Visible', 'off', 'Units', 'pixels', 'Position', [50 50 plot_view.figure_size_px], 'Color', [1 1 1], 'PaperPositionMode', 'auto');
cleanup = onCleanup(@() local_close(figure_handle));
axes_handle = axes('Parent', figure_handle);
D3RP_viewer_plot(axes_handle, quantity_key, item_indices, time_indices, D3RP_sol, conditions, rates, plot_view);
isFig = strcmp(extension, '.fig');
if isFig
    % a .fig opens with the visibility it was saved with
    set(figure_handle, 'Visible', 'on');
    hasSavefig = exist('savefig', 'file') == 2;
    if hasSavefig
        savefig(figure_handle, file_name);
    else
        hgsave(figure_handle, file_name);
    end
else
    print(figure_handle, file_name, formats{row, 2}, sprintf('-r%d', plot_view.resolution_dpi));
end
end

function local_close(figure_handle)
if ishandle(figure_handle)
    close(figure_handle);
end
end
