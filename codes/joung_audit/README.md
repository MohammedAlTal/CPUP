# Joung metadata audit

Document controls and perturbation metadata for a future evaluation. The double outcomes remain sealed.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/joung_audit/README.md)

## Documents

| File | Description |
| --- | --- |
| [joung_audit_protocol.md](joung_audit_protocol.md) | README. |

## Python modules

| File | Description |
| --- | --- |
| [joung_audit_conditionDesign.py](joung_audit_conditionDesign.py) | Parse isoform-specific ORF identifiers and remove fluorescent controls from target counts. |
| [joung_audit_conditionInventory.py](joung_audit_conditionInventory.py) | Count cells per annotated ORF combination without loading transcript measurements. |
| [joung_audit_designColumn.py](joung_audit_designColumn.py) | Decode a named observation annotation in legacy or current AnnData categorical format. |
| [joung_audit_fileDigest.py](joung_audit_fileDigest.py) | Hash an opaque source artifact in bounded chunks to identify the downloaded bytes. |
| [joung_audit_geoSamples.py](joung_audit_geoSamples.py) | Read only sample metadata records and classify deposited library types. |
| [joung_audit_lowerOrderSupport.py](joung_audit_lowerOrderSupport.py) | Enumerate observed combinations and require matched lower orders and a reference at the chosen support floor. |
| [joung_audit_markerAxis.py](joung_audit_markerAxis.py) | Count exact unique non-target gene symbols on the external feature axis for each shared panel. |
| [joung_audit_materializeArchive.py](joung_audit_materializeArchive.py) | Expand the compressed HDF5 container as opaque bytes before reading observation metadata. |
| [joung_audit_metadataCli.py](joung_audit_metadataCli.py) | Verify source artifacts and export design support, control feasibility and marker-axis coverage. |
| [joung_audit_metadataOnly.py](joung_audit_metadataOnly.py) | Read only the published TF assignments, available design strata, and the gene identifier axis. |
| [joung_audit_package.py](joung_audit_package.py) | Audit Joung perturbation design and replicate metadata. |
| [joung_audit_plotConditionSupport.py](joung_audit_plotConditionSupport.py) | Show the number of metadata rows assigned to each single and double factor combination. |
| [joung_audit_sourceDownload.py](joung_audit_sourceDownload.py) | Cache one exact published input and reject any file with a different SHA-256. |
