GERMLINE_BASE_TERMS = ('pharmacogenomic', 'cancer predisposition')  # based on graphkb.constants
VARIANT_CLASSES = {'Variant', 'CategoryVariant', 'PositionalVariant', 'CatalogueVariant'}

# all possible values for review status are: ['pending', 'not required', 'passed', 'failed', 'initial']
FAILED_REVIEW_STATUS = 'failed'

# Signatures
COSMIC_SIGNATURE_VARIANT_TYPE = 'high signature'
DMMR_SIGNATURE_HIGH_THRESHOLDS = {  # KBDEV-1595
    'ID2': 0.605,
    'SBS44': 0.15,
    'DBS7': 0.3,
}
DMMR_SIGNATURE_NAME = 'mismatch repair deficiency'
DMMR_SIGNATURE_VARIANT_TYPE = 'high signature'
HLA_SIGNATURE_VARIANT_TYPE = 'signature present'
TMB_SIGNATURE = 'mutation burden'
TMB_SIGNATURE_HIGH_THRESHOLD = (  # given in genomic mutations per mb
    # 10.0  # former value. GERO-296
    15.0  # SDEV-5856
)
TMB_SIGNATURE_VARIANT_TYPE = 'high signature'
# Mapping micro-satellite from pipeline terms to GraphKB terms
MSI_MAPPING = {
    'microsatellite instability': {  # MSI
        'displayName': 'microsatellite instability high signature',
        'signatureName': 'microsatellite instability',
        'variantTypeName': 'high signature',
    },
    'microsatellite stable': {  # MSS
        'displayName': 'microsatellite stable signature present',
        'signatureName': 'microsatellite stable',
        'variantTypeName': 'signature present',
    },
}
# Mapping hrd from pipeline terms to GraphKB terms
HRD_MAPPING = {
    'homologous recombination deficiency strong signature': {
        'displayName': 'homologous recombination deficiency strong signature',
        'signatureName': 'homologous recombination deficiency',
        'variantTypeName': 'strong signature',
    },
    'homologous recombination deficiency moderate signature': {
        'displayName': 'homologous recombination deficiency moderate signature',
        'signatureName': 'homologous recombination deficiency',
        'variantTypeName': 'moderate signature',
    },
}
HRD_SIGNATURE_OVER_CUTOFF = HRD_MAPPING['homologous recombination deficiency strong signature']
