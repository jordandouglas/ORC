package orc.beauti;

import java.util.ArrayList;
import java.util.List;

import beast.base.core.BEASTInterface;
import beast.base.core.Log;
import beastfx.app.inputeditor.BeautiDoc;

/**
 * Custom BEAUti connectors for the ORC template (fxtemplates/OptimisedRelaxedClock.xml).
 *
 * <p>Why this exists: an AdaptableOperatorSampler holds its trees in a <em>list</em> input
 * ("tree"). BEAUti's {@code <connect>} rules can only add to a list input, and only remove an
 * entry whose id they currently resolve to. If ORC is chosen while a partition still has its own
 * tree (Tree.t:p2) and the trees are linked afterwards, the rule starts resolving to the linked
 * tree and adds it, but nothing ever removes Tree.t:p2, which is left behind in the sampler.
 * Single-valued inputs do not have this problem, because setting them replaces the old value.</p>
 *
 * <p>This class is only loaded by BEAUti (via {@code <connect method="..."/>}), so beast.fx is
 * an optional ("requires static") dependency of the ORC module and headless BEAST is unaffected.</p>
 */
public class ORCBeautiConnectors {

    private static final String SAMPLER_PREFIX = "ORCAdaptableOperatorSampler_rates_";
    private static final String CLOCK_PREFIX = "OptimisedRelaxedClock";
    private static final String TREE_INPUT = "tree";

    private ORCBeautiConnectors() {
    }

    /**
     * Make the tree list of every ORC rates sampler equal to exactly the tree that its clock model
     * uses. The clock model's own "tree" input is single-valued and is already re-pointed
     * correctly by the ordinary connect rules, so it is the source of truth.
     *
     * <p>Called by BEAUti on every pass over the template rules, so it must be idempotent
     * (it does nothing when the list is already right). BEAUti ignores exceptions thrown from
     * here without a trace, hence the explicit logging.</p>
     */
    public static void syncSamplerTrees(BeautiDoc doc) {
        if (doc == null || doc.pluginmap == null) {
            return;
        }
        for (BEASTInterface sampler : new ArrayList<>(doc.pluginmap.values())) {
            String samplerID = sampler.getID();
            if (samplerID == null || !samplerID.startsWith(SAMPLER_PREFIX)) {
                continue;
            }
            try {
                syncSampler(doc, sampler, samplerID);
            } catch (Exception e) {
                Log.warning.println("ORC: could not sync trees of " +  samplerID +  ": " +  e);
            }
        }
    }

    private static void syncSampler(BeautiDoc doc, BEASTInterface sampler, String samplerID) {
        // "ORCAdaptableOperatorSampler_rates_root.c:p2" -> clock model "OptimisedRelaxedClock.c:p2"
        int i = samplerID.lastIndexOf(".c:");
        if (i < 0) {
            return;
        }
        BEASTInterface clock = doc.pluginmap.get(CLOCK_PREFIX + samplerID.substring(i));
        if (clock == null) {
            return;
        }
        Object clockTree = clock.getInputValue(TREE_INPUT);
        if (!(clockTree instanceof BEASTInterface tree)) {
            return;
        }
        if (!(sampler.getInputValue(TREE_INPUT) instanceof List<?> current)) {
            return;
        }

        boolean present = current.contains(tree);
        List<Object> stale = new ArrayList<>();
        for (Object o : current) {
            if (o != tree) {
                stale.add(o);
            }
        }
        if (present && stale.isEmpty()) {
            return;
        }

        // disconnect() also removes the sampler from the stale tree's outputs, so the old tree
        // is no longer reachable from the model and is not written to the XML.
        for (Object o : stale) {
            if (o instanceof BEASTInterface old) {
                doc.disconnect(old, samplerID, TREE_INPUT);
            }
        }
        if (!present) {
            doc.connect(tree, samplerID, TREE_INPUT);
        }
    }
}
