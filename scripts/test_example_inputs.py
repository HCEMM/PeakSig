import tempfile
import unittest
from pathlib import Path
from zipfile import ZipFile

from example_inputs import collection_dir, example_chromsizes, input_files


class ExampleInputsTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.cache = self.root / "cache"
        self.archive = self.root / "fetal_lung.zip"

    def write_archive(self, *, bad_member=None, annotation_name="Original.", sizes=None):
        with ZipFile(self.archive, "w") as archive:
            archive.writestr("__MACOSX/._fetal_lung", "not data")
            for name, content in {
                "bed_files.txt": "beds/Original.bed\n",
                "beds/Original.bed": "chr1\t10\t20\n",
                "bed_manifest.csv": "track_id,track_name,bed_file\n0,Original.,beds/Original.bed\n",
                "tracks.csv": "track_id,track_name\n0,Original.\n",
                "metadata.csv": "track_id,track_name\n0,Original.\n",
                "annotation.csv": f"track_id,track_name\n0,{annotation_name}\n",
            }.items():
                archive.writestr(f"fetal_lung/{name}", content)
            if sizes is not None:
                archive.writestr("fetal_lung/hg38.main.chromsizes", sizes)
            if bad_member:
                archive.writestr(bad_member, "not allowed")

    def test_archive_uses_original_manifest_names(self):
        self.write_archive()
        source = collection_dir(self.root, "fetal_lung", self.cache)
        self.assertEqual(input_files(source), [source / "beds/Original.bed"])
        self.assertFalse((source / "__MACOSX").exists())
        self.assertEqual(collection_dir(self.root, "fetal_lung", self.cache), source)

    def test_example_chromosomes_are_the_same_without_or_with_an_archive_copy(self):
        sizes = example_chromsizes()
        names = [row.split()[0] for row in sizes.read_text().splitlines()]
        self.assertEqual(names, [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"])
        self.write_archive()
        source = collection_dir(self.root, "fetal_lung", self.cache)
        self.assertEqual(example_chromsizes(source), sizes)
        self.write_archive(sizes=sizes.read_bytes())
        source = collection_dir(self.root, "fetal_lung", self.cache)
        self.assertEqual(example_chromsizes(source), sizes)

    def test_rejects_conflicting_archive_chromosome_sizes(self):
        self.write_archive(sizes="chr1\t1000\n")
        source = collection_dir(self.root, "fetal_lung", self.cache)
        with self.assertRaisesRegex(ValueError, "does not match the bundled"):
            example_chromsizes(source)

    def test_rejects_mismatched_metadata(self):
        self.write_archive(annotation_name="Different")
        source = collection_dir(self.root, "fetal_lung", self.cache)
        with self.assertRaisesRegex(ValueError, "annotation.csv does not match"):
            input_files(source)

    def test_rejects_escaping_archive_member(self):
        self.write_archive(bad_member="fetal_lung/../outside")
        with self.assertRaisesRegex(ValueError, "Unsafe archive member"):
            collection_dir(self.root, "fetal_lung", self.cache)


if __name__ == "__main__":
    unittest.main()
