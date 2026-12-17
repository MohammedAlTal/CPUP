# MED24 with other partners

Compare the ribosome-biogenesis response across MED24 partners and guide orders.

[Analysis code](../README.md) · [Repository guide](../../README.md) · [Results and figures](../../stats/med24_group/README.md)

## Python modules

| File | Description |
| --- | --- |
| [med24_group_alignOrders.py](med24_group_alignOrders.py) | Label the first guide target and count positive measurements without changing the canonical assignments. |
| [med24_group_compare.py](med24_group_compare.py) | Measure the Wessels ribosome-biogenesis response in MED24 pairs with non-Mediator targets. |
| [med24_group_guideSupport.py](med24_group_guideSupport.py) | Extract guide counts for assayed MED24 pairs outside Mediator from Wessels cell metadata. |
| [med24_group_package.py](med24_group_package.py) | Wessels ribosome-biogenesis RNA in MED24 pairs with non-Mediator partners. |
| [med24_group_partnerInventory.py](med24_group_partnerInventory.py) | Match every outside partner of MED24 in the cell inventory to the frozen Wessels counts. |
| [med24_group_plotPartnerOrders.py](med24_group_plotPartnerOrders.py) | Plot the weakest above-addition evidence across the two physical MED24 guide orders. |
| [med24_group_verifyPartners.py](med24_group_verifyPartners.py) | Verify the exported MED24 partner comparisons against the earlier Wessels archives. |
