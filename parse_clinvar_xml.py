"""Extract one row per ClinVarSet of ClinVar's XML release. usage: parse_clinvar_xml.py [XML [TSV]]"""
import csv
import os
import sys

import lxml.etree as ET
from tqdm import tqdm

ASSEMBLIES = ('GRCh37', 'GRCh38')
# Column suffix -> attribute of SequenceLocation
LOCATION = {
    'Chromosome': 'Chr', 'PositionVCF': 'positionVCF', 'ReferenceAlleleVCF': 'referenceAlleleVCF',
    'AlternateAlleleVCF': 'alternateAlleleVCF', 'Start': 'start', 'Stop': 'stop',
}
COLUMNS = [
    'MeasureSetID', 'MeasureSetAcc', 'MeasureSetVersion', 'AlleleID', 'MeasureType', 'CanonicalSPDI',
    *(f'{assembly}_{field}' for assembly in ASSEMBLIES for field in LOCATION),
    'MolecularConsequence', 'FunctionalConsequence',
    'ModeOfInheritance', 'PreferredValues', 'Citations', 'Comments', 'FamilyData',
    'RecordStatus', 'ClinicalSignificance', 'ReviewStatus', 'Description', 'DateLastEvaluated',
]


def join_texts(elements):
    return ';'.join(element.text for element in elements if element.text)


def extract_variant_data(clinvar_set):
    """The row of a ClinVarSet, or None if it does not describe a single variant."""
    assertion = clinvar_set.find('ReferenceClinVarAssertion')
    measure_set = assertion.find('MeasureSet[@Type="Variant"]') if assertion is not None else None
    measure = measure_set.find('Measure') if measure_set is not None else None
    if measure is None:
        return None

    row = {
        'MeasureSetID': measure_set.get('ID'),
        'MeasureSetAcc': measure_set.get('Acc'),
        'MeasureSetVersion': measure_set.get('Version'),
        'AlleleID': measure.get('ID'),
        'MeasureType': measure.get('Type'),
        'CanonicalSPDI': measure.findtext('CanonicalSPDI'),
        'ModeOfInheritance': join_texts(assertion.findall('AttributeSet/Attribute[@Type="ModeOfInheritance"]')),
        'PreferredValues': join_texts(measure.findall('Name/ElementValue[@Type="Preferred"]')),
        'Citations': ';'.join(c.findtext('ID') for c in clinvar_set.iterfind('.//Citation') if c.find('ID') is not None),
        'Comments': join_texts(clinvar_set.iterfind('.//Comment')),
        'FamilyData': ';'.join(f.get('NumFamilies') for f in clinvar_set.iterfind('.//FamilyData') if f.get('NumFamilies')),
        'RecordStatus': assertion.findtext('RecordStatus'),
    }
    for location in measure.findall('SequenceLocation'):
        if location.get('Assembly') in ASSEMBLIES:
            for field, attribute in LOCATION.items():
                row[f"{location.get('Assembly')}_{field}"] = location.get(attribute)
    for attribute in measure.findall('AttributeSet/Attribute'):
        if attribute.get('Type') in ('MolecularConsequence', 'FunctionalConsequence'):
            row[attribute.get('Type')] = attribute.text
    classification = assertion.find('Classifications/GermlineClassification')
    if classification is not None:
        row['ReviewStatus'] = classification.findtext('ReviewStatus')
        description = classification.find('Description')
        if description is not None:
            row['ClinicalSignificance'] = row['Description'] = description.text
            row['DateLastEvaluated'] = description.get('DateLastEvaluated')
    return row


def parse_variant_xml(xml_file, tsv_file):
    total = skipped = 0
    with open(xml_file, 'rb') as f, open(tsv_file, 'w', newline='') as out, \
            tqdm.wrapattr(f, 'read', total=os.path.getsize(xml_file), desc='Parsing ClinVar XML') as stream:
        writer = csv.DictWriter(out, fieldnames=COLUMNS, delimiter='\t')
        writer.writeheader()
        for _, element in ET.iterparse(stream, tag='ClinVarSet'):
            total += 1
            row = extract_variant_data(element)
            if row:
                writer.writerow(row)
            else:
                skipped += 1
            # Free the parsed sets, which the root element would otherwise keep.
            element.clear()
            while element.getprevious() is not None:
                del element.getparent()[0]
    print(f'{total} ClinVarSet elements, {skipped} without a single variant, written to {tsv_file}')


if __name__ == '__main__':
    parse_variant_xml(*(sys.argv[1:] + ['ClinVarRCVRelease_00-latest.xml', 'output.tsv'][len(sys.argv) - 1:]))
