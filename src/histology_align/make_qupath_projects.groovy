/**
 * Build or extend one QuPath project per sample, linking (not copying) its images.
 * Called by histology_align.qupath:  QuPath script make_qupath_projects.groovy --args <jobs.json>
 * jobs.json = list of {dir, sample_id, images:[{name, key, path, kind, type, description, extra,
 *                      channels:[[name, r, g, b], ...], channel_single:[name, r, g, b]}]}
 * Safe to re-run: an image already in the project is not added again and annotations are kept; an image added earlier
 * under another QC grade is renamed; channel names and colours are applied again on every run.
 * channels is applied when the image has that many channels, channel_single when it has one channel.
 * An image marked extra (another stain of the in situ run as its own file) is left out when the in situ image
 * itself already opens with all its stains (a Xenium output folder does; a single DAPI file does not).
 * Do not run while the project is open in QuPath.
 */
import com.google.gson.Gson
import java.awt.image.BufferedImage
import qupath.lib.common.ColorTools
import qupath.lib.gui.commands.ProjectCommands
import qupath.lib.images.ImageData
import qupath.lib.images.servers.ImageChannel
import qupath.lib.images.servers.ImageServerMetadata
import qupath.lib.images.servers.ImageServerProvider
import qupath.lib.projects.ProjectIO
import qupath.lib.projects.Projects

def chan = { c -> ImageChannel.getInstance(c[0] as String, ColorTools.packRGB(c[1] as int, c[2] as int, c[3] as int)) }
def jobs = new Gson().fromJson(new File(args[0]).text, List.class)
int made = 0, updated = 0, added = 0
for (job in jobs) {
    def dir = new File(job.dir as String)
    def qpproj = new File(dir, "project.qpproj")
    boolean isNew = !qpproj.exists()
    if (isNew) dir.mkdirs()
    def project = isNew ? Projects.createProject(dir, BufferedImage.class) : ProjectIO.loadProject(qpproj, BufferedImage.class)
    int inSituChannels = 0
    for (im in job.images) {
        if (im.extra && inSituChannels > 1) {
            println "IMG ${dir.name} | ${im.name} | left out (the in situ image already shows ${inSituChannels} stains)"
            continue
        }
        def entry = project.getImageList().find { it.getImageName() == (im.name as String) }
        if (entry == null && im.key != null) {
            // same image, added earlier under another QC grade: keep it (and its annotations), rename it
            entry = project.getImageList().find { it.getImageName().startsWith(im.key as String) }
            if (entry != null) entry.setImageName(im.name as String)
        }
        boolean newEntry = entry == null
        if (newEntry) {
            def uri = new File(im.path as String).toURI().toString()
            def support = ImageServerProvider.getPreferredUriImageSupport(BufferedImage.class, uri)
            entry = project.addImage(support.builders.get(0))
            entry.setImageName(im.name as String)
            entry.getMetadata().put("sample_id", job.sample_id as String)
            entry.getMetadata().put("kind", im.kind as String)
            added++
        }
        def imageData = entry.readImageData()
        def server = imageData.getServer()
        int n = server.nChannels()
        if (inSituChannels == 0 && (im.kind as String) == "in_situ") inSituChannels = n
        // the image type is set here so that QuPath does not ask when the image is first opened
        if (newEntry) imageData.setImageType(ImageData.ImageType.valueOf(im.type as String))
        String colours = "colours unchanged"
        if ((im.type as String) == "FLUORESCENCE") {
            def chans = null
            if (im.channels != null && im.channels.size() == n) chans = im.channels.collect { chan(it) }
            else if (im.channel_single != null && n == 1) chans = [chan(im.channel_single)]
            if (chans != null) {
                imageData.updateServerMetadata(new ImageServerMetadata.Builder(server.getMetadata()).channels(chans).build())
                colours = chans.collect { it.getName() }.join(", ")
            }
        }
        entry.saveImageData(imageData)
        if (newEntry) entry.setThumbnail(ProjectCommands.getThumbnailRGB(imageData.getServer()))
        entry.setDescription(im.description as String)      // QC text is refreshed on every run
        def s = imageData.getServer()
        println "IMG ${dir.name} | ${im.name} | ${newEntry ? 'added' : 'kept'} | ${s.getWidth()} x ${s.getHeight()} | " +
                "${n} channels (${colours}) | ${s.getPixelCalibration().getAveragedPixelSizeMicrons()} um/px"
        s.close()
    }
    project.syncChanges()
    if (isNew) made++ else updated++
    println "${isNew ? 'MADE' : 'UPDATED'} ${dir.name} (${project.getImageList().size()} images)"
}
println "DONE made=${made} updated=${updated} images_added=${added}"
