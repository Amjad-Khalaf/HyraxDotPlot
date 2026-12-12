document.addEventListener("DOMContentLoaded", () => {
    const icon = document.createElement("link");

    icon.rel = "icon";
    icon.type = "image/png";
    icon.href = "favicon_padded.png?v=1";

    document.head.appendChild(icon);
});