from multiqc.utils.util_functions import compress_number_lists_for_json


def test_large_integer_json():
    values = [1, 2**64 - 1]
    assert compress_number_lists_for_json({"values": values}) == {"values": values}
    assert list(compress_number_lists_for_json([1, 2])) == [1, 2]
