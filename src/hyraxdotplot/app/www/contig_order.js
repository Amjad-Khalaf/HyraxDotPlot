
(function () {
    "use strict";

    const initialized = new WeakSet();

    function initializeList(list) {
        if (initialized.has(list)) {
            return;
        }

        initialized.add(list);

        const inputId = list.dataset.inputId;
        const datasetId = list.dataset.datasetId;
        const panel = list.closest(".contig-order-panel");

        function getItems() {
            return Array.from(list.children);
        }

        function getOrder() {
            return getItems().map(
                item => item.dataset.contig
            );
        }

        const originalOrder = getOrder();

        function sendOrder() {
            if (window.Shiny) {
                Shiny.setInputValue(
                    inputId,
                    {
                        dataset_id: datasetId,
                        order: getOrder()
                    },
                    {
                        priority: "event"
                    }
                );
            }
        }

        Sortable.create(list, {
            animation: 150,
            //handle: ".contig-drag-handle",
            draggable: ".contig-item",
            ghostClass: "contig-ghost",
            chosenClass: "contig-chosen",
            direction: "vertical",
            scroll: true,

            onEnd: function (event) {
                if (event.oldIndex !== event.newIndex) {
                    sendOrder();
                }
            }
        });

        panel.querySelectorAll(
            "[data-order-action]"
        ).forEach(button => {

            button.addEventListener("click", function () {
                const action = button.dataset.orderAction;
                const items = getItems();

                if (action === "reset") {
                    const positions = new Map(
                        originalOrder.map(
                            (name, index) => [name, index]
                        )
                    );

                    items.sort((a, b) =>
                        positions.get(a.dataset.contig) -
                        positions.get(b.dataset.contig)
                    );
                }

                if (action === "length") {
                    items.sort((a, b) =>
                        Number(b.dataset.length) -
                        Number(a.dataset.length)
                    );
                }

                if (action === "reverse") {
                    items.reverse();
                }

                items.forEach(item => {
                    list.appendChild(item);
                });

                sendOrder();
            });
        });
    }

    function initializeLists() {
        document.querySelectorAll(
            ".contig-sortable-list"
        ).forEach(initializeList);
    }

    function start() {
        initializeLists();

        const observer = new MutationObserver(
            initializeLists
        );

        observer.observe(document.body, {
            childList: true,
            subtree: true
        });
    }

    if (document.readyState === "loading") {
        document.addEventListener(
            "DOMContentLoaded",
            start
        );
    } else {
        start();
    }
})();